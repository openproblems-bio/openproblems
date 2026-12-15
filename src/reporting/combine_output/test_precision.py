import json
import math
import shutil
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/combine_output/combine_output",
  "resources_dir": ".",
}
## VIASH END

# Give every result of task_results_v4 metric values with more than 4 decimals and
# check that combine_output doesn't round them.
processed = Path(meta["resources_dir"]) / "resources_test/openproblems/task_results_v4/processed"
work_dir = Path(tempfile.mkdtemp())

results = json.loads((processed / "results.json").read_text())
expected = []
for i, result in enumerate(results):
  result["metric_values"] = [
    0.123456789012 + i / 1000 + j / 1e6
    for j in range(len(result["metric_values"]))
  ]
  expected.append(result["metric_values"])
assert any(expected), "Expected results with metric values"
(work_dir / "results.json").write_text(json.dumps(results))

output = work_dir / "task_results.json"

print(">> Run combine_output", flush=True)
subprocess.run(
  [
    meta["executable"],
    "--input_task_info", processed / "task_info.json",
    "--input_dataset_info", processed / "dataset_info.json",
    "--input_method_info", processed / "method_info.json",
    "--input_metric_info", processed / "metric_info.json",
    "--input_results", work_dir / "results.json",
    "--input_quality_control", processed / "quality_control.json",
    "--output", output,
  ],
  check=True,
)

print(">> Check that the metric values are not rounded", flush=True)
combined = json.loads(output.read_text())
assert len(combined["results"]) == len(expected)
for result, expected_values in zip(combined["results"], expected):
  assert len(result["metric_values"]) == len(expected_values)
  for value, expected_value in zip(result["metric_values"], expected_values):
    assert math.isclose(value, expected_value, rel_tol=1e-12), f"Metric value {expected_value} was written as {value}"

shutil.rmtree(work_dir)

print("All checks succeeded!", flush=True)
