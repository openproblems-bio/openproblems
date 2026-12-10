import json
import math
import subprocess
import tempfile
from pathlib import Path

import yaml

## VIASH START
meta = {
  "executable": "target/executable/reporting/get_results/get_results",
  "resources_dir": ".",
}
## VIASH END

# the results of a task_template run in which true_labels failed with exit code 3 and
# random_labels was not applicable (exit code 99), see scripts/create_test_resources/task_results_v5.py
resources = Path(meta["resources_dir"]) / "resources_test/openproblems/task_results_v5"
output = Path(tempfile.mkdtemp()) / "results.json"

print(">> Run get_results with --input_runs", flush=True)
subprocess.run(
  [
    meta["executable"],
    "--input_runs", resources / "raw/runs.yaml",
    "--input_dataset_info", resources / "processed/dataset_info.json",
    "--input_method_info", resources / "processed/method_info.json",
    "--input_metric_info", resources / "processed/metric_info.json",
    "--output", output,
  ],
  check=True,
)

print(">> Check results", flush=True)
results = json.loads(output.read_text())
by_method = {}
for result in results:
  by_method.setdefault(result["method_name"], []).append(result)

for method, exit_code in [("true_labels", 3), ("random_labels", 99)]:
  assert method in by_method, f"The run of {method} is missing from the results"
  for result in by_method[method]:
    assert not result["succeeded"], f"{method} should have failed"
    assert result["run_exit_code"] == [exit_code], f"{method} should have exit code {exit_code}, got {result['run_exit_code']}"
    assert result["metric_values"] == [], f"{method} should have no scores"

succeeded = [result for result in results if result["succeeded"]]
assert succeeded, "Expected runs that succeeded"
for result in succeeded:
  assert result["run_exit_code"] == [0]
  assert len(result["metric_values"]) == len(result["metric_names"]) > 0, f"{result['method_name']} should have scores"
  assert all(component["succeeded"] for component in result["metric_components"])

print(">> Check that the metric values are not rounded", flush=True)
runs = yaml.safe_load((resources / "raw/runs.yaml").read_text())
raw_values = sorted(
  value
  for run in runs
  for value in run.get("metric_values") or []
  if value is not None and math.isfinite(value)
)
result_values = sorted(
  value
  for result in results
  for value in result["metric_values"]
  if value is not None
)
assert raw_values, "Expected metric values in runs.yaml"
assert len(result_values) == len(raw_values), f"Expected {len(raw_values)} metric values, got {len(result_values)}"
for raw, value in zip(raw_values, result_values):
  assert math.isclose(raw, value, rel_tol=1e-12), f"Metric value {raw} was written as {value}"

print("All checks succeeded!", flush=True)
