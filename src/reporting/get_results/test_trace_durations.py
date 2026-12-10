import csv
import json
import math
import shutil
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/get_results/get_results",
  "resources_dir": ".",
}
## VIASH END

# Nextflow writes durations such as "850ms", "2.1s", "1m 1s" or "1d 2h 3m" in the
# trace. Rewrite every duration in the trace of task_results_v4 to one of these and
# check that get_results converts it to the right number of seconds.
resources = Path(meta["resources_dir"]) / "resources_test/openproblems/task_results_v4"
durations = {
  "850ms": 0.85,
  "2.1s": 2.1,
  "1m 1s": 61,
  "1h 2m 3s": 3723,
  "1d 2h": 93600,
}

for duration, expected_secs in durations.items():
  print(f">> Check duration '{duration}'", flush=True)
  work_dir = Path(tempfile.mkdtemp())

  with open(resources / "raw/trace.txt", newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")
    fieldnames = reader.fieldnames
    rows = [{**row, "realtime": duration} for row in reader]
  with open(work_dir / "trace.txt", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

  output = work_dir / "results.json"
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

  results = json.loads(output.read_text())
  run_durations = [
    secs
    for result in results
    for run in [result, *result["metric_components"]]
    for secs in run["run_duration_secs"]
    if secs is not None
  ]
  assert run_durations, "Expected results with a run duration"
  for secs in run_durations:
    assert math.isclose(secs, expected_secs), f"Duration '{duration}' should be {expected_secs} seconds, got {secs}"

  shutil.rmtree(work_dir)

print("All checks succeeded!", flush=True)
