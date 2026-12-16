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

# Check that every parameter set of a method counts as expected results, instead of
# the results of extra parameter sets being flagged as surplus (negative % missing).
datasets = ["dataset_a", "dataset_b"]
controls = ["negative_control", "positive_control"]
method_paramsets = {
  "negative_control": [None],
  "positive_control": ["seed_1", "seed_2"],
  "method_a": ["paramset_1", "paramset_2"],
}
scores = {"negative_control": 0.0, "positive_control": 1.0, "method_a": 0.5}
all_results = [
  result(dataset, method, {"accuracy": scores[method]}, paramset=paramset)
  for dataset in datasets
  for method, paramsets in method_paramsets.items()
  for paramset in paramsets
]


def check(qc, label, value, severity=None):
  """Check the value of a QC entry, and its severity (or only that it is flagged if None)."""
  assert label in qc, f"QC check '{label}' is missing"
  entry = qc[label]
  assert math.isclose(entry["value"], value, abs_tol=1e-6), f"QC check '{label}' should have value {value}, got {entry['value']}"
  if severity is None:
    assert entry["severity"] > 0, f"QC check '{label}' should be flagged"
  else:
    assert entry["severity"] == severity, f"QC check '{label}' should have severity {severity}, got {entry['severity']}"


def run(results):
  return run_generate_qc(
    meta["executable"],
    task_info=info("test_task"),
    dataset_info=[info(dataset) for dataset in datasets],
    method_info=method_info(method_paramsets, controls),
    metric_info=metric_info({"accuracy": True}),
    results=results,
  )


print(">> Run generate_qc on complete results", flush=True)
qc = run(all_results)

# 2 datasets × (1 + 2 + 2) method parameter sets × 1 metric
check(qc, "Task number of results", 10, 0)
for dataset in datasets:
  check(qc, f"Dataset '{dataset}' % missing", 0, 0)
for method in method_paramsets:
  check(qc, f"Method '{method}' % missing", 0, 0)
check(qc, "Metric 'accuracy' % missing", 0, 0)
# 2 datasets × 3 control method parameter sets
check(qc, "Metric 'accuracy' number of control methods", 6, 0)

print(">> Run generate_qc with a missing result of one parameter set", flush=True)
qc = run([
  res
  for res in all_results
  if not (res["dataset_name"] == "dataset_b" and res["paramset_name"] == "paramset_2")
])

# 1 out of 2 datasets × 2 parameter sets is missing
check(qc, "Method 'method_a' % missing", 0.25, 2)
check(qc, "Method 'positive_control' % missing", 0, 0)
check(qc, "Dataset 'dataset_a' % missing", 0, 0)
check(qc, "Dataset 'dataset_b' % missing", 0.2)

print(">> A repeated score cannot replace a different parameter set", flush=True)
# Keep ten rows, but report seed_1 twice instead of seed_2 on dataset_b.
qc = run([
  {**res, "paramset_name": "seed_1"}
  if res["dataset_name"] == "dataset_b" and res["paramset_name"] == "seed_2"
  else res
  for res in all_results
])
check(qc, "Task number of results", 9, 1)
check(qc, "Dataset 'dataset_b' % missing", 0.2, 2)
check(qc, "Method 'positive_control' % missing", 0.25, 2)
check(qc, "Metric 'accuracy' % missing", 0.1, 1)
check(qc, "Metric 'accuracy' number of control methods", 5, 3)
check(qc, "Task number of duplicate scores", 1, 3)

print(">> A duplicate on an otherwise complete run is still flagged", flush=True)
qc = run(all_results + [all_results[0]])
check(qc, "Task number of results", 10, 0)
check(qc, "Task number of duplicate scores", 1, 3)
check(qc, "Method 'negative_control' % missing", 0, 0)
check(qc, "Metric 'accuracy' number of control methods", 6, 0)

print("All checks succeeded!", flush=True)
