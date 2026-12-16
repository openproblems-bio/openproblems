import csv
import json
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/get_results/get_results",
  "resources_dir": ".",
}
## VIASH END

# Processes are tagged "<dataset>.<method>[.<paramset>][.<metric>]". Add two processes
# to the trace of task_results_v4:
# - a metric component that is not in the metric info, which should be left out
#   instead of becoming a parameter set of the method
# - a failed run of a variant of bbknn (a parameter set without scores), which should
#   be reported as a failed result
resources = Path(meta["resources_dir"]) / "resources_test/openproblems/task_results_v4"
work_dir = Path(tempfile.mkdtemp())
dataset = "cellxgene_census/dkd"
method_process = f"auto:run_benchmark:run_wf:runEachWf:bbknn:processWf:bbknn_process ({dataset}/log_cp10k.bbknn)"

with open(resources / "raw/trace.txt", newline="") as f:
  reader = csv.DictReader(f, delimiter="\t")
  fieldnames = reader.fieldnames
  rows = list(reader)
template = next(row for row in rows if row["name"] == method_process)
next_task_id = max(int(row["task_id"]) for row in rows) + 1
rows += [
  {
    **template,
    "task_id": str(next_task_id),
    "hash": "aa/000001",
    "name": f"auto:run_benchmark:run_wf:runEachWf:metric_q:processWf:metric_q_process ({dataset}/log_cp10k.bbknn.metric_q)",
  },
  {
    **template,
    "task_id": str(next_task_id + 1),
    "hash": "aa/000002",
    "name": f"auto:run_benchmark:run_wf:runEachWf:bbknn:processWf:bbknn_process ({dataset}/log_cp10k.bbknn.bbknn_full_scaled)",
    "status": "FAILED",
    "exit": "1",
  },
]
with open(work_dir / "trace.txt", "w", newline="") as f:
  writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
  writer.writeheader()
  writer.writerows(rows)

output = work_dir / "results.json"
print(">> Run get_results", flush=True)
subprocess.run(
  [
    meta["executable"],
    "--input_scores", resources / "raw/score_uns.yaml",
    "--input_trace", work_dir / "trace.txt",
    "--input_dataset_info", resources / "processed/dataset_info.json",
    "--input_method_info", resources / "processed/method_info.json",
    "--input_metric_info", resources / "processed/metric_info.json",
    "--output", output,
  ],
  check=True,
)

print(">> Check the parameter sets of bbknn", flush=True)
results = json.loads(output.read_text())
bbknn = [result for result in results if result["method_name"] == "bbknn"]
paramsets = {result["paramset_name"] for result in bbknn}
assert "metric_q" not in paramsets, "The unknown metric 'metric_q' became a parameter set of bbknn"
assert {None, "dummy_paramset_1", "dummy_paramset_2"} <= paramsets, f"Expected the parameter sets in the scores, got {paramsets}"

variant = [result for result in bbknn if result["paramset_name"] == "bbknn_full_scaled"]
assert len(variant) == 1, f"Expected one result for the failed variant, got {len(variant)}"
assert variant[0]["dataset_name"] == dataset
assert not variant[0]["succeeded"], "The run of the variant should have failed"
assert variant[0]["run_exit_code"] == [1], f"Expected exit code 1, got {variant[0]['run_exit_code']}"

print("All checks succeeded!", flush=True)
