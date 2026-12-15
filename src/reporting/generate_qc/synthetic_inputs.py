"""Helpers to run generate_qc on small synthetic inputs in the tests."""

import json
import subprocess
import tempfile
from collections.abc import Collection, Iterable
from pathlib import Path
from typing import Any

Json = dict[str, Any]


def info(name: str, **kwargs: Any) -> Json:
  """Info entry for a task, dataset, method or metric with every expected field."""
  return {
    "name": name,
    "label": name,
    "commit": "abc123",
    "summary": f"Summary of {name}",
    "description": f"Description of {name}",
    "references": {"doi": ["10.0000/test"], "bibtex": []},
    **kwargs,
  }


def method_info(methods: Iterable[str], controls: Collection[str]) -> list[Json]:
  return [
    info(name, type="control_method" if name in controls else "method")
    for name in methods
  ]


def metric_info(maximize: dict[str, bool], component_name: str = "metric_comp") -> list[Json]:
  """Metric info for a dict of metric name -> maximize."""
  return [
    info(name, maximize=value, component_name=component_name)
    for name, value in maximize.items()
  ]


def result(
  dataset: str,
  method: str,
  metric_values: dict[str, float],
  paramset: str | None = None,
  succeeded: bool = True,
  component_name: str = "metric_comp",
) -> Json:
  """A result of a method (parameter set) on a dataset, with a dict of metric name -> value."""
  run: Json = {
    "run_duration_secs": [1.0],
    "run_cpu_pct": [100.0],
    "run_peak_memory_mb": [100.0],
    "run_disk_read_mb": [1.0],
    "run_disk_write_mb": [1.0],
    "run_exit_code": [0 if succeeded else 1],
  }
  return {
    "dataset_name": dataset,
    "method_name": method,
    "paramset_name": paramset,
    "paramset": None,
    "succeeded": succeeded,
    **run,
    "metric_names": list(metric_values),
    "metric_values": list(metric_values.values()),
    "metric_components": [
      {
        "component_name": component_name,
        "metric_names": list(metric_values),
        "succeeded": succeeded,
        **run,
      }
    ] if metric_values else [],
  }


def run_generate_qc(
  executable: str,
  task_info: Json,
  dataset_info: list[Json],
  method_info: list[Json],
  metric_info: list[Json],
  results: list[Json],
) -> dict[str, Json]:
  """Run generate_qc on the inputs and return the QC entries by label."""
  work_dir = Path(tempfile.mkdtemp())
  inputs: Json = {
    "task_info": task_info,
    "dataset_info": dataset_info,
    "method_info": method_info,
    "metric_info": metric_info,
    "results": results,
  }
  for name, content in inputs.items():
    (work_dir / f"{name}.json").write_text(json.dumps(content, indent=2))
  output = work_dir / "quality_control.json"

  subprocess.run(
    [
      executable,
      "--input_task_info", work_dir / "task_info.json",
      "--input_dataset_info", work_dir / "dataset_info.json",
      "--input_method_info", work_dir / "method_info.json",
      "--input_metric_info", work_dir / "metric_info.json",
      "--input_results", work_dir / "results.json",
      "--output", output,
    ],
    check=True,
  )

  return {entry["label"]: entry for entry in json.loads(output.read_text())}
