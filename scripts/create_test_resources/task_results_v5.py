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

The benchmark is run from a build of task_template, so nothing needs to be built. Run from the
root of the repository, which needs Docker, Nextflow, yq, and write access to the LaminDB
instance in `.lamin/current_instance`:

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

TASK_TEMPLATE = "https://github.com/openproblems-bio/task_template"
# the build (build/main) of the first commit that writes runs.yaml, openproblems-bio/task_template#24
TASK_TEMPLATE_BUILD = "5373e5bf3534671dc9df97c139e0133d1c2ee395"
# the control methods that are made to fail, with the error they print and their exit code
FAILURES = {
  "true_labels": ("Error: simulated failure", 3),
  "random_labels": ("Method not applicable", 99),
}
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

# check out the build of task_template
task_dir = temp_dir / "task_template"
task_dir.mkdir()
run("git", "init", "--quiet", cwd=task_dir)
run("git", "fetch", "--quiet", "--depth", "1", TASK_TEMPLATE, TASK_TEMPLATE_BUILD, cwd=task_dir)
run("git", "checkout", "--quiet", "FETCH_HEAD", cwd=task_dir)

# make the control methods fail, in the scripts that their nextflow modules run
for method, (error, exit_code) in FAILURES.items():
  module = task_dir / "target" / "nextflow" / "control_methods" / method / "main.nf"
  code = module.read_text()
  assert code.count("\n## VIASH END\n") == 1
  failure = f"\n## VIASH END\n\nimport sys\nprint({error!r}, file=sys.stderr)\nsys.exit({exit_code})\n"
  module.write_text(code.replace("\n## VIASH END\n", failure))
  # pull its image first, or the log of the pull ends up in the error of the run
  run("docker", "pull", "--quiet", f"ghcr.io/openproblems-bio/task_template/control_methods/{method}:build_main", cwd=task_dir)

# download its test resources
run(helpers.REPO_ROOT / "scripts" / "sync_resources.sh", cwd=task_dir)

# run the benchmark
resources = "resources_test/task_template/cxg_mouse_pancreas_atlas"
publish_dir = temp_dir / "benchmark"
# carry on when a run fails, like a benchmark run on the cluster does after its retries
ignore_errors = temp_dir / "ignore_errors.config"
ignore_errors.write_text("process.errorStrategy = 'ignore'\n")
run(
  "nextflow", "run", ".",
  "-main-script", "target/nextflow/workflows/run_benchmark/main.nf",
  "-profile", "docker",
  "-with-trace", publish_dir / "trace.txt",
  "-c", "common/nextflow_helpers/labels_ci.config",
  "-c", ignore_errors,
  "--id", "cxg_mouse_pancreas_atlas",
  "--input_train", f"{resources}/train.anndata.zarr",
  "--input_test", f"{resources}/test.anndata.zarr",
  "--input_solution", f"{resources}/solution.anndata.zarr",
  "--output_state", "state.yaml",
  "--publish_dir", publish_dir,
  cwd=task_dir,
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
for method, (_, exit_code) in FAILURES.items():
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
