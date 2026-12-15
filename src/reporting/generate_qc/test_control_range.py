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

# Check that datasets without a usable control range (no control scores, or controls
# with the same score) are left out of the scaling checks, instead of turning the
# scaling checks of the whole metric into missing values.
controls = ["negative_control", "positive_control"]
scores = {
  # dataset: {method: accuracy}
  "dataset_a": {"negative_control": 0.0, "positive_control": 1.0, "method_a": 0.5},
  # the controls failed on this dataset
  "dataset_b": {"method_a": 0.7},
  # the controls have the same score on this dataset
  "dataset_c": {"negative_control": 0.5, "positive_control": 0.5, "method_a": 0.9},
}

print(">> Run generate_qc", flush=True)
qc = run_generate_qc(
  meta["executable"],
  task_info=info("test_task"),
  dataset_info=[info(dataset) for dataset in scores],
  method_info=method_info(["negative_control", "positive_control", "method_a"], controls),
  metric_info=metric_info({"accuracy": True}),
  results=[
    result(dataset, method, {"accuracy": score})
    for dataset, method_scores in scores.items()
    for method, score in method_scores.items()
  ],
)

print(">> Check scaling", flush=True)
expected = {
  "Worst 'accuracy' score for 'negative_control'": 0,
  "Best 'accuracy' score for 'negative_control'": 0,
  "Worst 'accuracy' score for 'positive_control'": 1,
  "Best 'accuracy' score for 'positive_control'": 1,
  "Worst 'accuracy' score for 'method_a'": 0.5,
  "Best 'accuracy' score for 'method_a'": 0.5,
  "Metric 'accuracy' % outside range": 0,
  "Metric 'accuracy' worst score % outside range": 0,
  "Metric 'accuracy' best score % outside range": 0,
}
for label, value in expected.items():
  assert label in qc, f"QC check '{label}' is missing"
  entry = qc[label]
  assert math.isclose(entry["value"], value, abs_tol=1e-6), f"QC check '{label}' should be {value}, got {entry['value']}"
  assert entry["severity"] == 0, f"QC check '{label}' should have severity 0, got {entry['severity']}"

# dataset_b and dataset_c can't be scaled, which should be reported
label = "Metric 'accuracy' % datasets without control range"
entry = qc[label]
assert math.isclose(entry["value"], 2 / 3, abs_tol=1e-3), f"QC check '{label}' should be 2/3, got {entry['value']}"
assert entry["severity"] == 3, f"QC check '{label}' should have severity 3, got {entry['severity']}"
assert "dataset_b, dataset_c" in entry["message"], f"QC check '{label}' should list the datasets"

print("All checks succeeded!", flush=True)
