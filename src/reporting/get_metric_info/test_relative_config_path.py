import json
import re
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/get_metric_info/get_metric_info",
  "resources_dir": ".",
}
## VIASH END

# CI builds store the path of the config relative to the repository (e.g.
# "src/methods/logistic_regression/config.vsh.yaml"). Make the absolute paths in
# task_results_v4 relative and check the links.
raw = Path(meta["resources_dir"]) / "resources_test/openproblems/task_results_v4/raw"
work_dir = Path(tempfile.mkdtemp())

configs, n_replaced = re.subn(
  r'^(\s*config: )["\']?/\S*?/(src/\S*?/config\.vsh\.yaml)["\']?$',
  r'\1"\2"',
  (raw / "metric_configs.yaml").read_text(),
  flags=re.MULTILINE,
)
assert n_replaced > 0, "Expected configs with an absolute path"
(work_dir / "metric_configs.yaml").write_text(configs)

output = work_dir / "metric_info.json"
print(">> Run get_metric_info", flush=True)
subprocess.run(
  [meta["executable"], "--input", work_dir / "metric_configs.yaml", "--output", output],
  check=True,
)

print(">> Check the links", flush=True)
metric_info = json.loads(output.read_text())
assert metric_info, "Expected metric info"
for metric in metric_info:
  name = metric["name"]
  implementation = metric["link_implementation"]
  assert "/src/" in implementation, f"Implementation link of '{name}' should point to src/: {implementation}"
  component_dir = implementation.split("/src/", 1)[1]
  image = metric["link_container_image"]
  assert "src/" not in image, f"Container image link of '{name}' contains 'src/': {image}"
  assert component_dir in image, f"Container image link of '{name}' should contain '{component_dir}': {image}"

print("All checks succeeded!", flush=True)
