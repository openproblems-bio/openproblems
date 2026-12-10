"""Helpers to render reports from modified task results in the tests."""

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any

Json = dict[str, Any]


def load_task_results(resources_dir: str) -> Json:
  """The task results of task_results_v4."""
  path = Path(resources_dir) / "resources_test/openproblems/task_results_v4/processed/task_results.json"
  return json.loads(path.read_text())


def render_report(executable: str, task_results: Json, env: dict[str, str] | None = None) -> str:
  """Render a report of the task results (with extra environment variables) and return the HTML."""
  work_dir = Path(tempfile.mkdtemp())
  input = work_dir / "task_results.json"
  output = work_dir / "report.html"
  input.write_text(json.dumps(task_results))

  subprocess.run(
    [executable, "--input_task_results", input, "--output", output],
    check=True,
    env={**os.environ, **(env or {})},
  )

  return output.read_text()


def tables(html: str) -> list[dict[str, list[Any]]]:
  """The data of the tables (reactable widgets) in a report, as dicts of columns."""
  widgets = re.findall(
    r'<script type="application/json" data-for="htmlwidget-[^"]+">(.*?)</script>',
    html,
    flags=re.DOTALL,
  )
  data = []
  for widget in widgets:
    tag = json.loads(widget).get("x", {}).get("tag", {})
    columns = tag.get("attribs", {}).get("data") if isinstance(tag, dict) else None
    if isinstance(columns, dict):
      data.append(columns)
  return data


def raw_scores(html: str) -> dict[str, list[Any]]:
  """The data of the raw scores table in a report."""
  matches = [
    table
    for table in tables(html)
    if "method" in table and "dataset" in table and "mean_score" not in table
  ]
  assert len(matches) == 1, f"Expected one raw scores table, found {len(matches)}"
  return matches[0]
