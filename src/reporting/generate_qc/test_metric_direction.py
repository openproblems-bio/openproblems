import json
import math
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/generate_qc/generate_qc",
  "resources_dir": ".",
}
## VIASH END

# Check that the metric scaling QC uses each metric's direction. Both metrics below
# are scored so that, after scaling against the controls (and reversing the scores
# for the minimized metric), every method gets the same scaled score for each metric.
work_dir = Path(tempfile.mkdtemp())

controls = ["negative_control", "positive_control"]
metric_values = {
  # method: (accuracy, error)
  "negative_control": (0.2, 0.8),
  "positive_control": (0.8, 0.2),
  "method_a": (0.65, 0.35),
  "method_b": (0.05, 0.95),
}
expected_scaled = {
  "negative_control": 0.0,
  "positive_control": 1.0,
  "method_a": 0.75,
  "method_b": -0.25,
}


def info(name, **kwargs):
  return {
    "name": name,
    "label": name,
    "commit": "abc123",
    "summary": f"Summary of {name}",
    "description": f"Description of {name}",
    "references": {"doi": ["10.0000/test"], "bibtex": []},
    **kwargs,
  }


task_info = info("test_task")
dataset_info = [info("dataset_a")]
method_info = [
  info(name, type="control_method" if name in controls else "method")
  for name in metric_values
]
metric_info = [
  info("accuracy", maximize=True, component_name="metric_comp"),
  info("error", maximize=False, component_name="metric_comp"),
]
results = [
  {
    "dataset_name": "dataset_a",
    "method_name": method,
    "paramset_name": method,
    "paramset": None,
    "succeeded": True,
    "run_duration_secs": [1.0],
    "run_cpu_pct": [100.0],
    "run_peak_memory_mb": [100.0],
    "run_disk_read_mb": [1.0],
    "run_disk_write_mb": [1.0],
    "run_exit_code": [0],
    "metric_names": ["accuracy", "error"],
    "metric_values": list(values),
    "metric_components": [
      {
        "component_name": "metric_comp",
        "metric_names": ["accuracy", "error"],
        "succeeded": True,
        "run_duration_secs": [1.0],
        "run_cpu_pct": [100.0],
        "run_peak_memory_mb": [100.0],
        "run_disk_read_mb": [1.0],
        "run_disk_write_mb": [1.0],
        "run_exit_code": [0],
      }
    ],
  }
  for method, values in metric_values.items()
]

inputs = {
  "task_info": task_info,
  "dataset_info": dataset_info,
  "method_info": method_info,
  "metric_info": metric_info,
  "results": results,
}
for name, content in inputs.items():
  (work_dir / f"{name}.json").write_text(json.dumps(content, indent=2))
output = work_dir / "quality_control.json"

print(">> Run generate_qc", flush=True)
subprocess.run(
  [
    meta["executable"],
    "--input_task_info", work_dir / "task_info.json",
    "--input_dataset_info", work_dir / "dataset_info.json",
    "--input_method_info", work_dir / "method_info.json",
    "--input_metric_info", work_dir / "metric_info.json",
    "--input_results", work_dir / "results.json",
    "--output", output,
  ],
  check=True,
)

print(">> Check scaled scores", flush=True)
qc = {entry["label"]: entry for entry in json.loads(output.read_text())}

for metric in ["accuracy", "error"]:
  for method, expected in expected_scaled.items():
    for kind in ["Worst", "Best"]:
      label = f"{kind} '{metric}' score for '{method}'"
      assert label in qc, f"QC check '{label}' is missing"
      value = qc[label]["value"]
      assert math.isclose(value, expected, abs_tol=1e-6), (
        f"QC check '{label}' should be {expected}, got {value}"
      )

  # only method_b scores outside of the control range
  label = f"Metric '{metric}' % outside range"
  value = qc[label]["value"]
  assert math.isclose(value, 0.25, abs_tol=1e-6), f"QC check '{label}' should be 0.25, got {value}"

print("All checks succeeded!", flush=True)
