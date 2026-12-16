import json
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/get_task_info/get_task_info",
  "resources_dir": ".",
}
## VIASH END

# The author of task_results_v5 has extra info fields (email, twitter, linkedin).
# Check that these are written as strings, not as arrays.
raw = Path(meta["resources_dir"]) / "resources_test/openproblems/task_results_v5/raw"
output = Path(tempfile.mkdtemp()) / "task_info.json"

print(">> Run get_task_info", flush=True)
subprocess.run(
  [
    meta["executable"],
    "--input", raw / "task_info.yaml",
    "--timestamp", "2026-01-01T00:00:00Z",
    "--output", output,
  ],
  check=True,
)

print(">> Check the author info", flush=True)
task_info = json.loads(output.read_text())
infos = [author["info"] for author in task_info["authors"] if author["info"]]
assert infos, "Expected authors with extra info fields"
for info in infos:
  assert "github" not in info and "orcid" not in info, f"github and orcid should not be in the extra info: {info}"
  for field, value in info.items():
    assert isinstance(value, str), f"Author info field '{field}' should be a string, got {value!r}"

print("All checks succeeded!", flush=True)
