import json
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/get_metric_info/get_metric_info",
  "resources_dir": ".",
}
## VIASH END

# Disable the first metric component of task_results_v4 ('asw_batch') and check that it is
# left out, instead of becoming a null in the output.
raw = Path(meta["resources_dir"]) / "resources_test/openproblems/task_results_v4/raw"
work_dir = Path(tempfile.mkdtemp())

configs = (raw / "metric_configs.yaml").read_text()
assert configs.startswith("- name: asw_batch\n"), "Expected 'asw_batch' to be the first config"
configs = configs.replace("\n  status: enabled\n", "\n  status: disabled\n", 1)
(work_dir / "metric_configs.yaml").write_text(configs)

output = work_dir / "metric_info.json"
print(">> Run get_metric_info", flush=True)
subprocess.run(
  [meta["executable"], "--input", work_dir / "metric_configs.yaml", "--output", output],
  check=True,
)

print(">> Check that 'asw_batch' is left out", flush=True)
metric_info = json.loads(output.read_text())
assert metric_info, "Expected metric info"
assert None not in metric_info, "The output contains null"
names = [metric["component_name"] for metric in metric_info]
assert "asw_batch" not in names, "The disabled metric 'asw_batch' is in the output"

print("All checks succeeded!", flush=True)
