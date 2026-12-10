#!/bin/bash

# Run process_task_results on Seqera Cloud with the latest build of this repository, on
# the raw results of a benchmark run on S3.
#
# Usage: src/reporting/process_task_results/run_nf_tower_test.sh [<run dir>]
#
# <run dir> defaults to the batch integration run that the task_results_v4 test resources
# are made from. The processed results are published to <run dir>/report. Needs `tw` and
# the AWS CLI.

# fail on error
set -e

# ensure we're in the root of the repo, tw reads the nextflow config from there
REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

INPUT_DIR="${1:-s3://openproblems-data/resources/task_batch_integration/results/run_2025-01-23_18-03-16}"
INPUT_DIR="${INPUT_DIR%/}"
# not the run dir itself: labels_tw.config writes the trace of this run to
# <publish_dir>/trace.txt, which would overwrite the trace of the benchmark
OUTPUT_DIR="$INPUT_DIR/report"

cat > /tmp/params.yaml << HERE
id: process
input_task_info: "$INPUT_DIR/task_info.yaml"
input_dataset_info: "$INPUT_DIR/dataset_uns.yaml"
input_method_configs: "$INPUT_DIR/method_configs.yaml"
input_metric_configs: "$INPUT_DIR/metric_configs.yaml"
output_state: state.yaml
publish_dir: "$OUTPUT_DIR"
HERE

# a run with a runs.yaml has all of its results in there, older runs have them
# in score_uns.yaml and trace.txt
if aws s3 ls "$INPUT_DIR/runs.yaml" > /dev/null; then
  echo "input_runs: \"$INPUT_DIR/runs.yaml\"" >> /tmp/params.yaml
else
  echo "input_scores: \"$INPUT_DIR/score_uns.yaml\"" >> /tmp/params.yaml
  echo "input_trace: \"$INPUT_DIR/trace.txt\"" >> /tmp/params.yaml
fi

# the task_info.yaml of older runs has no timestamp, so pass the one in the name
# of the run (run_YYYY-MM-DD_HH-MM-SS); a timestamp in task_info.yaml takes precedence
if [[ "$INPUT_DIR" =~ /run_([0-9]{4}-[0-9]{2}-[0-9]{2})_([0-9]{2})-([0-9]{2})-([0-9]{2})$ ]]; then
  echo "timestamp: \"${BASH_REMATCH[1]}T${BASH_REMATCH[2]}:${BASH_REMATCH[3]}:${BASH_REMATCH[4]}Z\"" >> /tmp/params.yaml
fi

tw launch https://github.com/openproblems-bio/openproblems.git \
  --revision build/main \
  --pull-latest \
  --main-script target/nextflow/reporting/process_task_results/main.nf \
  --workspace 53907369739130 \
  --compute-env 7gRyww9YNGb0c6BUBtLhDP \
  --params-file /tmp/params.yaml \
  --config common/nextflow_helpers/labels_tw.config
