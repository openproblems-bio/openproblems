# /// script
# requires-python = ">=3.12"
# dependencies = ["lamindb==2.12.2", "pyyaml"]
# ///
"""Test resources: task results in the v4 format.

The raw results of a batch integration benchmark run (score_uns.yaml, trace.txt and the
task, dataset, method and metric info), and the output of `reporting/process_task_results`
on them.

Run from the root of the repository, which needs the AWS CLI with read access to
`s3://openproblems-data/resources`, Docker, Nextflow, the components built with
`viash ns build`, and write access to the LaminDB instance in `.lamin/current_instance`:

    AWS_PROFILE=op uv run scripts/create_test_resources/task_results_v4.py

The outputs are stored as one collection, whose uri is printed at the end. Pin that
version in `info.test_resources` of `_viash.yaml`.
"""

import copy
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import lamindb as ln
import yaml

sys.path.insert(0, "common/helper_functions")
import lamin_helpers as helpers  # noqa: E402

RUN_DIR = "s3://openproblems-data/resources/task_batch_integration/results/run_2025-01-23_18-03-16"
# the raw task_info.yaml has no timestamp, so the one of the run is passed explicitly
TIMESTAMP = "2025-01-23T18:03:16Z"
RAW_FILES = ["task_info.yaml", "dataset_uns.yaml", "method_configs.yaml", "metric_configs.yaml", "score_uns.yaml", "trace.txt"]
PROCESSED_FILES = [
  "task_info.json", "dataset_info.json", "method_info.json", "metric_info.json",
  "results.json", "quality_control.json", "task_results.json",
]


def add_dummy_paramsets(scores_path, trace_path):
  """Copy the scores and trace rows of one method to two dummy paramsets.

  get_results keys its output by paramset as well as by method, but this run predates
  paramsets. The trace rows are tagged "<dataset>.<method>.<paramset>[.<metric>]", like a
  run_benchmark workflow would.
  """
  scores = yaml.safe_load(scores_path.read_text())
  method_id = scores[0]["method_id"]
  paramsets = {
    "dummy_paramset_1": {"learning_rate": 0.1, "n_iterations": 100, "mode": "fast"},
    "dummy_paramset_2": {"learning_rate": 0.01, "n_iterations": 500, "mode": "accurate"},
  }

  for entry in [entry for entry in scores if entry["method_id"] == method_id]:
    for paramset_name, paramset in paramsets.items():
      scores.append({**copy.deepcopy(entry), "paramset_name": paramset_name, "paramset": dict(paramset)})
  scores_path.write_text(yaml.safe_dump(scores, sort_keys=False))

  lines = trace_path.read_text().splitlines()
  name_ix = lines[0].split("\t").index("name")
  new_lines = []
  for line in lines[1:]:
    fields = line.split("\t")
    process, _, tag = fields[name_ix].partition(" (")
    tag_parts = tag.rstrip(")").split(".")
    if len(tag_parts) < 2 or tag_parts[1] != method_id:
      continue
    for paramset_name in paramsets:
      fields[name_ix] = f"{process} ({'.'.join(tag_parts[:2] + [paramset_name] + tag_parts[2:])})"
      new_lines.append("\t".join(fields))
  trace_path.write_text("\n".join(lines + new_lines) + "\n")


helpers.track("scripts/create_test_resources/task_results_v4.py")

output_dir = Path(tempfile.mkdtemp()) / "task_results_v4"
raw_dir = output_dir / "raw"

for file in RAW_FILES:
  subprocess.run(["aws", "s3", "cp", "--only-show-errors", f"{RUN_DIR}/{file}", str(raw_dir / file)], check=True)

add_dummy_paramsets(raw_dir / "score_uns.yaml", raw_dir / "trace.txt")

work_dir = Path(tempfile.mkdtemp())
subprocess.run(
  [
    "nextflow", "run", str(helpers.REPO_ROOT / "target/nextflow/reporting/process_task_results/main.nf"),
    "-profile", "docker",
    "-work-dir", str(work_dir / "work"),
    "--input_task_info", raw_dir / "task_info.yaml",
    "--input_dataset_info", raw_dir / "dataset_uns.yaml",
    "--input_method_configs", raw_dir / "method_configs.yaml",
    "--input_metric_configs", raw_dir / "metric_configs.yaml",
    "--input_scores", raw_dir / "score_uns.yaml",
    "--input_trace", raw_dir / "trace.txt",
    "--timestamp", TIMESTAMP,
    "--output_state", "state.yaml",
    "--publish_dir", output_dir / "processed",
  ],
  cwd=work_dir,
  env={**os.environ, "NXF_VER": "25.10.5"},
  check=True,
)
shutil.rmtree(work_dir)

helpers.save_collection(
  output_dir,
  [f"raw/{file}" for file in RAW_FILES] + [f"processed/{file}" for file in PROCESSED_FILES],
  key=f"resources_test/{helpers.TASK}/task_results_v4",
  description="Task results in the v4 format (score_uns.yaml and trace.txt) of a batch integration run, raw and processed",
)

ln.finish()
