import sys

## VIASH START
meta = {
  "executable": "target/executable/reporting/render_report/render_report",
  "resources_dir": ".",
}
## VIASH END

sys.path.insert(0, meta["resources_dir"])
from report_helpers import load_task_results, render_report

# Render the report of task_results_v4 without access to CrossRef, as on a compute
# node without internet, by sending all requests to a proxy that doesn't exist.
# The references should be shown as links to their DOIs.
task_results = load_task_results(meta["resources_dir"])
no_network = {
  proxy: "http://127.0.0.1:9"
  for proxy in ["http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY"]
}

print(">> Render the report without network access", flush=True)
html = render_report(meta["executable"], task_results, env=no_network)

print(">> Check the references", flush=True)
assert '<a href=\\"https://doi.org/' in html or '<a href="https://doi.org/' in html, "Expected links to the DOIs of the references"

print("All checks succeeded!", flush=True)
