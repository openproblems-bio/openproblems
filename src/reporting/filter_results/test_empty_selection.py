import json
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/filter_results/filter_results",
  "resources_dir": ".",
}
## VIASH END

# Check that a selection that leaves nothing (e.g. a typo in --datasets_include) fails
# with a clear error, instead of writing empty outputs.
processed = Path(meta["resources_dir"]) / "resources_test/openproblems/task_results_v4/processed"
method_names = [method["name"] for method in json.loads((processed / "method_info.json").read_text())]


def filter_results(*args):
  work_dir = Path(tempfile.mkdtemp())
  return subprocess.run(
    [
      meta["executable"],
      "--input_dataset_info", processed / "dataset_info.json",
      "--input_method_info", processed / "method_info.json",
      "--input_metric_info", processed / "metric_info.json",
      "--input_results", processed / "results.json",
      "--output_dataset_info", work_dir / "dataset_info.json",
      "--output_method_info", work_dir / "method_info.json",
      "--output_metric_info", work_dir / "metric_info.json",
      "--output_results", work_dir / "results.json",
      *args,
    ],
    capture_output=True,
    text=True,
  )


print(">> Include a dataset that doesn't exist", flush=True)
run = filter_results("--datasets_include", "cellxgene_census/does_not_exist")
assert run.returncode != 0, "filter_results should fail when no dataset is included"
assert "None of the datasets to include were found" in run.stderr, run.stderr

print(">> Exclude all methods", flush=True)
run = filter_results("--methods_exclude", ";".join(method_names))
assert run.returncode != 0, "filter_results should fail when all methods are excluded"
assert "leaves no methods" in run.stderr, run.stderr

print(">> Include an existing method", flush=True)
run = filter_results("--methods_include", method_names[0])
assert run.returncode == 0, run.stderr

print("All checks succeeded!", flush=True)
