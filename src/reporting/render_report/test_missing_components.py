import math
import sys

## VIASH START
meta = {
  "executable": "target/executable/reporting/render_report/render_report",
  "resources_dir": ".",
}
## VIASH END

sys.path.insert(0, meta["resources_dir"])
from report_helpers import load_task_results, raw_scores, render_report

# get_results leaves metric_components empty when it can't match the metric processes
# in the trace to a result. Empty the metric components of one method of
# task_results_v4 and check that its scores are still in the report.
method = "combat"
task_results = load_task_results(meta["resources_dir"])
expected = {}
for result in task_results["results"]:
  if result["method_name"] == method:
    result["metric_components"] = []
    expected[result["dataset_name"]] = dict(zip(result["metric_names"], result["metric_values"]))
assert expected, f"Expected results for '{method}'"

print(">> Render the report", flush=True)
html = render_report(meta["executable"], task_results)

print(f">> Check the raw scores of '{method}'", flush=True)
method_label = next(m["label"] for m in task_results["method_info"] if m["name"] == method)
dataset_labels = {d["name"]: d["label"] for d in task_results["dataset_info"]}
table = raw_scores(html)
rows = [i for i, label in enumerate(table["method"]) if label == method_label]
assert rows, f"Expected rows for '{method_label}' in the raw scores"
for i in rows:
  dataset = next(name for name, label in dataset_labels.items() if label == table["dataset"][i])
  for metric, value in expected[dataset].items():
    shown = table[metric][i]
    # missing scores are shown as "NA"
    assert isinstance(shown, (int, float)) and math.isclose(shown, value, rel_tol=1e-6), (
      f"Raw score of '{metric}' for '{method}' on '{dataset}' should be {value}, got {shown}"
    )

print("All checks succeeded!", flush=True)
