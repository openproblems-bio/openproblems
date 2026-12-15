import sys

## VIASH START
meta = {
  "executable": "target/executable/reporting/render_report/render_report",
  "resources_dir": ".",
}
## VIASH END

sys.path.insert(0, meta["resources_dir"])
from report_helpers import load_task_results, render_report

# Let the metric components of task_results_v4 fail on every run, while the methods
# (including the controls) succeed. The report can't normalize the scores, but should
# still render.
task_results = load_task_results(meta["resources_dir"])
for result in task_results["results"]:
  result["metric_names"] = []
  result["metric_values"] = []
  for component in result["metric_components"]:
    component["succeeded"] = False

print(">> Render the report", flush=True)
html = render_report(meta["executable"], task_results)

print(">> Check the normalization", flush=True)
assert "No normalization performed" in html, "Expected the report to say that no normalization was performed"

print("All checks succeeded!", flush=True)
