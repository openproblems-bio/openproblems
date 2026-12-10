import json
import re
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/get_method_info/get_method_info",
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
  (raw / "method_configs.yaml").read_text(),
  flags=re.MULTILINE,
)
assert n_replaced > 0, "Expected configs with an absolute path"
(work_dir / "method_configs.yaml").write_text(configs)

output = work_dir / "method_info.json"
print(">> Run get_method_info", flush=True)
subprocess.run(
  [meta["executable"], "--input", work_dir / "method_configs.yaml", "--output", output],
  check=True,
)

print(">> Check the links", flush=True)
method_info = json.loads(output.read_text())
assert method_info, "Expected method info"
for method in method_info:
  name = method["name"]
  implementation = method["link_implementation"]
  assert "/src/" in implementation, f"Implementation link of '{name}' should point to src/: {implementation}"
  component_dir = implementation.split("/src/", 1)[1]
  image = method["link_container_image"]
  assert "src/" not in image, f"Container image link of '{name}' contains 'src/': {image}"
  assert component_dir in image, f"Container image link of '{name}' should contain '{component_dir}': {image}"

print("All checks succeeded!", flush=True)
