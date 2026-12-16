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

# Check that generate_qc reports missing scores instead of crashing when no result
# has any metric values, e.g. because the metric component failed on every run.
datasets = ["dataset_a"]
methods = ["negative_control", "positive_control", "method_a"]
controls = ["negative_control", "positive_control"]


def run(results):
  return run_generate_qc(
    meta["executable"],
    task_info=info("test_task"),
    dataset_info=[info(dataset) for dataset in datasets],
    method_info=method_info(methods, controls),
    metric_info=metric_info({"accuracy": True}),
    results=results,
  )


def check_all_missing(qc):
  label = "Task number of results"
  assert qc[label]["value"] == 0, f"QC check '{label}' should be 0, got {qc[label]['value']}"
  assert qc[label]["severity"] == 3, f"QC check '{label}' should have severity 3"
  label = "Metric 'accuracy' % missing"
  assert math.isclose(qc[label]["value"], 1), f"QC check '{label}' should be 1, got {qc[label]['value']}"
  assert qc[label]["severity"] == 3, f"QC check '{label}' should have severity 3"


print(">> Run generate_qc when the metric component failed on every run", flush=True)
results = []
for dataset in datasets:
  for method in methods:
    res = result(dataset, method, {})
    res["metric_components"] = [
      {**result(dataset, method, {"accuracy": 0.5}, succeeded=False)["metric_components"][0]}
    ]
    results.append(res)
qc = run(results)
check_all_missing(qc)
label = "Metric component 'metric_comp' % failed"
assert math.isclose(qc[label]["value"], 1), f"QC check '{label}' should be 1, got {qc[label]['value']}"

print(">> Run generate_qc when no result has metric components", flush=True)
qc = run([result(dataset, method, {}) for dataset in datasets for method in methods])
check_all_missing(qc)

print(">> Run generate_qc without results", flush=True)
qc = run([])
check_all_missing(qc)

print(">> Check exact severity boundaries for missing scores and failed components", flush=True)
# Each method succeeds. A failed metric component leaves its score missing,
# so the failure rate over all processes is half the missing score rate.
datasets = [f"dataset_{i}" for i in range(10)]
for n_failed in (1, 2, 3, 4, 6):
  results = []
  for i, dataset in enumerate(datasets):
    for method in methods:
      res = result(dataset, method, {"accuracy": 0.5}, succeeded=i >= n_failed)
      if i < n_failed:
        res = result(dataset, method, {}) | {"metric_components": res["metric_components"]}
      results.append(res)
  qc = run(results)
  for label in (
    "Task number of results",
    "Metric 'accuracy' % missing",
    "Method 'method_a' % missing",
    "Metric component 'metric_comp' % failed",
  ):
    assert qc[label]["severity"] == min(n_failed, 3), (label, n_failed, qc[label])
  assert qc["Task number of successful processes"]["severity"] == n_failed // 2

print("All checks succeeded!", flush=True)
