# /// script
# requires-python = ">=3.12"
# dependencies = ["lamindb==2.12.2", "pyyaml"]
# ///
"""Test resources: task results in the v5 format.

The results of a run of the benchmark of task_template on its test resources, with the runs
of every method and metric in `runs.yaml`, and the output of `reporting/process_task_results`
on them with `--input_runs`, as the benchmark reports them. Two control methods are made to
fail, so that the results have a failed run (`true_labels`, exit code 3) and a run that is not
applicable (`random_labels`, exit code 99). The work directories of the runs are left out.

Run from the root of the repository, which needs Docker, Nextflow, and write access to the
LaminDB instance in `.lamin/current_instance`:

    uv run scripts/create_test_resources/task_results_v5.py

The resources used by each run differ between runs, so every rerun gives a new version. The
outputs are stored as one folder artifact, whose uri is printed at the end. Pin that version
in `info.test_resources` of `_viash.yaml`.
"""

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

# the test resources of task_template, in its _viash.yaml
TEST_RESOURCES = "lamin://openproblems-bio/openproblems-staging/artifact"
# the control methods that are made to fail, with their exit code
FAILURES = {"true_labels": 3, "random_labels": 99}
RUN_CONFIG = """\
// read the lamin:// uris of the inputs, without tracking the run, since no instance is set
plugins {
  id 'nf-lamin@1.0.1'
}
process {
  // carry on when a run fails, like a benchmark run on the cluster does after its retries
  errorStrategy = 'ignore'
  // make the control methods fail: nextflow puts the shell of a task in its command as it is,
  // so the task runs this command in the container of the method instead of its script
  withName: 'true_labels_process' {
    shell = ['bash', '-c', "'echo \\"Error: simulated failure\\" >&2; exit 3'"]
  }
  withName: 'random_labels_process' {
    shell = ['bash', '-c', "'echo \\"Method not applicable\\" >&2; exit 99'"]
  }
}
"""
RAW_FILES = ["runs.yaml", "score_uns.yaml", "task_info.yaml", "dataset_uns.yaml", "method_configs.yaml", "metric_configs.yaml"]
PROCESSED_FILES = [
  "results.json", "task_info.json", "dataset_info.json", "method_info.json", "metric_info.json",
  "quality_control.json", "task_results.json",
]


def run(*cmd, cwd):
  # newer versions of nextflow can't parse the nextflow.config that viash generates
  subprocess.run([str(x) for x in cmd], cwd=cwd, env={**os.environ, "NXF_VER": "25.10.5"}, check=True)


def drop_work_dirs(record):
  """Leave out the work directories, which are paths on the machine that ran the benchmark."""
  record.pop("work_dir", None)
  for attempt in record.get("previous_attempts") or []:
    attempt.pop("work_dir", None)
  return record


helpers.track("scripts/create_test_resources/task_results_v5.py")

temp_dir = Path(tempfile.mkdtemp())
output_dir = temp_dir / "task_results_v5"
(output_dir / "raw").mkdir(parents=True)
(output_dir / "processed").mkdir()

run_config = temp_dir / "run.config"
run_config.write_text(RUN_CONFIG)

# pull the images of the failing methods first, or the log of the pull ends up in their errors
for method in FAILURES:
  run("docker", "pull", "--quiet", f"ghcr.io/openproblems-bio/task_template/control_methods/{method}:build_main", cwd=temp_dir)

# run the benchmark of the latest build of task_template
publish_dir = temp_dir / "benchmark"
run(
  "nextflow", "run", "openproblems-bio/task_template",
  "-revision", "build/main",
  "-latest",
  "-main-script", "target/nextflow/workflows/run_benchmark/main.nf",
  "-profile", "docker",
  "-with-trace", publish_dir / "trace.txt",
  "-c", helpers.REPO_ROOT / "common/nextflow_helpers/labels_ci.config",
  "-c", run_config,
  "--id", "cxg_mouse_pancreas_atlas",
  "--input_train", f"{TEST_RESOURCES}/NsJwuDTbqnyGJPMk0002",
  "--input_test", f"{TEST_RESOURCES}/8UY6t4fSkjaJSg2C0002",
  "--input_solution", f"{TEST_RESOURCES}/0z9bLjAKN6phOpHy0002",
  "--output_state", "state.yaml",
  "--publish_dir", publish_dir,
  cwd=temp_dir,
)

# the results of the benchmark, and their report without the html, which is large
for file in RAW_FILES:
  shutil.copy(publish_dir / "results" / file, output_dir / "raw" / file)
for file in PROCESSED_FILES:
  shutil.copy(publish_dir / "report" / file, output_dir / "processed" / file)

runs_file = output_dir / "raw" / "runs.yaml"
runs = [drop_work_dirs(record) for record in yaml.safe_load(runs_file.read_text())]
runs_file.write_text(yaml.safe_dump(runs, sort_keys=False))

# check that the failures are in the runs
exit_codes = {record["method_id"]: record.get("exit_code") for record in runs if record["step"] == "method"}
for method, exit_code in FAILURES.items():
  assert exit_codes.get(method) == exit_code, f"Expected {method} to exit with {exit_code}, got {exit_codes.get(method)}"

artifact = helpers.save_artifact(
  output_dir,
  key=f"resources_test/{helpers.TASK}/task_results_v5",
  description="Task results in the v5 format (runs.yaml) of a task_template run with a failed and a not applicable method, raw and processed",
)
print(f"lamin://{helpers.INSTANCE}/artifact/{artifact.uid}")

# the containers leave files owned by root in the work directories
shutil.rmtree(temp_dir, ignore_errors=True)
ln.finish()
