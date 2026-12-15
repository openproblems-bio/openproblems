import json
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/get_method_info/get_method_info",
  "resources_dir": ".",
}
## VIASH END

# Disable the first method of task_results_v4 ('embed_cell_types') and check that it is
# left out, instead of becoming a null in the output.
raw = Path(meta["resources_dir"]) / "resources_test/openproblems/task_results_v4/raw"
work_dir = Path(tempfile.mkdtemp())

configs = (raw / "method_configs.yaml").read_text()
assert configs.startswith("- name: embed_cell_types\n"), "Expected 'embed_cell_types' to be the first config"
configs = configs.replace("\n  status: enabled\n", "\n  status: disabled\n", 1)
(work_dir / "method_configs.yaml").write_text(configs)

output = work_dir / "method_info.json"
print(">> Run get_method_info", flush=True)
subprocess.run(
  [meta["executable"], "--input", work_dir / "method_configs.yaml", "--output", output],
  check=True,
)

print(">> Check that 'embed_cell_types' is left out", flush=True)
method_info = json.loads(output.read_text())
assert method_info, "Expected method info"
assert None not in method_info, "The output contains null"
names = [method["name"] for method in method_info]
assert "embed_cell_types" not in names, "The disabled method 'embed_cell_types' is in the output"

print("All checks succeeded!", flush=True)
