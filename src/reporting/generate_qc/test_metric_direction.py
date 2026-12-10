import math
import sys

## VIASH START
meta = {
  "executable": "target/executable/reporting/generate_qc/generate_qc",
  "resources_dir": "src/reporting/generate_qc",
}
## VIASH END

sys.path.insert(0, meta["resources_dir"])
from synthetic_inputs import info, method_info, metric_info, result, run_generate_qc

# Check that the metric scaling QC uses each metric's direction. Both metrics below
# are scored so that, after scaling against the controls (and reversing the scores
# for the minimized metric), every method gets the same scaled score for each metric.
controls = ["negative_control", "positive_control"]
metric_values = {
  # method: (accuracy, error)
  "negative_control": (0.2, 0.8),
  "positive_control": (0.8, 0.2),
  "method_a": (0.65, 0.35),
  "method_b": (0.05, 0.95),
}
expected_scaled = {
  "negative_control": 0.0,
  "positive_control": 1.0,
  "method_a": 0.75,
  "method_b": -0.25,
}

print(">> Run generate_qc", flush=True)
qc = run_generate_qc(
  meta["executable"],
  task_info=info("test_task"),
  dataset_info=[info("dataset_a")],
  method_info=method_info(metric_values, controls),
  metric_info=metric_info({"accuracy": True, "error": False}),
  results=[
    result("dataset_a", method, {"accuracy": accuracy, "error": error})
    for method, (accuracy, error) in metric_values.items()
  ],
)

print(">> Check scaled scores", flush=True)
for metric in ["accuracy", "error"]:
  for method, expected in expected_scaled.items():
    for kind in ["Worst", "Best"]:
      label = f"{kind} '{metric}' score for '{method}'"
      assert label in qc, f"QC check '{label}' is missing"
      value = qc[label]["value"]
      assert math.isclose(value, expected, abs_tol=1e-6), (
        f"QC check '{label}' should be {expected}, got {value}"
      )

  # only method_b scores outside of the control range
  label = f"Metric '{metric}' % outside range"
  value = qc[label]["value"]
  assert math.isclose(value, 0.25, abs_tol=1e-6), f"QC check '{label}' should be 0.25, got {value}"

print("All checks succeeded!", flush=True)
