import sys

## VIASH START
meta = {
  "executable": "target/executable/reporting/render_report/render_report",
  "resources_dir": ".",
}
## VIASH END

sys.path.insert(0, meta["resources_dir"])
from report_helpers import load_task_results, raw_scores, render_report

# Give the results of every control method of task_results_v4 a parameter set. The
# report shows each parameter set as a method of its own ("<method>.<paramset>"),
# which should still be recognised as a control method.
task_results = load_task_results(meta["resources_dir"])
controls = [
  method["name"]
  for method in task_results["method_info"]
  if method["type"] == "control_method"
]
for result in task_results["results"]:
  if result["method_name"] in controls:
    result["paramset_name"] = "seed_1"

print(">> Render the report", flush=True)
html = render_report(meta["executable"], task_results)

print(">> Check the normalization", flush=True)
assert "No normalization performed" not in html, "The control methods with a parameter set were not recognised"
assert "Some control method results are missing" not in html, "The control methods with a parameter set were not recognised"

methods = set(raw_scores(html)["method"])
for method in task_results["method_info"]:
  if method["name"] in controls:
    label = f"{method['label']} (seed_1)"
    assert label in methods, f"Expected control method '{label}' in the raw scores, got {sorted(methods)}"

print("All checks succeeded!", flush=True)
