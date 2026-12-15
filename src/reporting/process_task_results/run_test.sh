#!/bin/bash

# fail on error
set -e

# ensure we're in the root of the repo
REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

for TASK in "task_perturbation_prediction"; do
# for TASK in "label_projection"; do
  BASE_DIR="s3://openproblems-data/resources/$TASK/results"

  # find subdir in bucket with latest date
  DATE=$(aws s3 ls "$BASE_DIR/" --recursive | awk '{print $4}' | grep 'task_info.yaml' | sort -r | head -n 1 | sed 's#.*/run_\(.*\)/[^/]*$#\1#')
  if [ -z "$DATE" ]; then
    echo "No results found in $BASE_DIR" >&2
    exit 1
  fi

  INPUT_DIR="$BASE_DIR/run_$DATE"
  TASK_STRIP_PREFIX=$(echo $TASK | sed 's/task_//')
  OUTPUT_DIR="../website/results/$TASK_STRIP_PREFIX/data"

  # a run with a runs.yaml has all of its results in there, older runs have them
  # in score_uns.yaml and trace.txt
  if aws s3 ls "$INPUT_DIR/runs.yaml" > /dev/null; then
    RESULTS_ARGS=(--input_runs "$INPUT_DIR/runs.yaml")
  else
    RESULTS_ARGS=(--input_scores "$INPUT_DIR/score_uns.yaml" --input_trace "$INPUT_DIR/trace.txt")
  fi

  # the task_info.yaml of older runs has no timestamp, so pass the one in the name
  # of the run (YYYY-MM-DD_HH-MM-SS); a timestamp in task_info.yaml takes precedence
  TIMESTAMP_ARGS=()
  if [[ "$DATE" =~ ^([0-9]{4}-[0-9]{2}-[0-9]{2})_([0-9]{2})-([0-9]{2})-([0-9]{2})$ ]]; then
    TIMESTAMP_ARGS=(--timestamp "${BASH_REMATCH[1]}T${BASH_REMATCH[2]}:${BASH_REMATCH[3]}:${BASH_REMATCH[4]}Z")
  fi

  # # temp sync
  # aws s3 sync $INPUT_DIR output/temp

  echo "Processing $TASK - $DATE -> $OUTPUT_DIR"

  # start the run
  NXF_VER=23.10.0 nextflow run . \
    -main-script target/nextflow/reporting/process_task_results/main.nf \
    -profile docker \
    -resume \
    -c common/nextflow_helpers/labels_ci.config \
    --id "process" \
    --input_task_info "$INPUT_DIR/task_info.yaml" \
    "${TIMESTAMP_ARGS[@]}" \
    --input_dataset_info "$INPUT_DIR/dataset_uns.yaml" \
    --input_method_configs "$INPUT_DIR/method_configs.yaml" \
    --input_metric_configs "$INPUT_DIR/metric_configs.yaml" \
    "${RESULTS_ARGS[@]}" \
    --output_state "state.yaml" \
    --publish_dir "$OUTPUT_DIR"

  # cause quarto rerender to index page when in preview mode
  touch ../website/results/$TASK_STRIP_PREFIX/index.qmd
done