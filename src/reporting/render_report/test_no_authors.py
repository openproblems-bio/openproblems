import sys

## VIASH START
meta = {
  "executable": "target/executable/reporting/render_report/render_report",
  "resources_dir": ".",
}
## VIASH END

sys.path.insert(0, meta["resources_dir"])
from report_helpers import load_task_results, render_report

# The schema allows a task without authors. Remove the authors of task_results_v4 and
# check that the report still renders.
task_results = load_task_results(meta["resources_dir"])
task_results["task_info"]["authors"] = []

print(">> Render the report", flush=True)
html = render_report(meta["executable"], task_results)

print(">> Check the authors", flush=True)
assert "No authors listed." in html, "Expected the report to say that there are no authors"

print("All checks succeeded!", flush=True)
