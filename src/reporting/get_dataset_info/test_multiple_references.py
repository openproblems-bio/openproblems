import json
import subprocess
import tempfile
from pathlib import Path

## VIASH START
meta = {
  "executable": "target/executable/reporting/get_dataset_info/get_dataset_info",
  "resources_dir": ".",
}
## VIASH END

# Give the first dataset of task_results_v4 several references (two bibliography keys
# and a DOI) and check that they are all resolved.
raw = Path(meta["resources_dir"]) / "resources_test/openproblems/task_results_v4/raw"
work_dir = Path(tempfile.mkdtemp())


def get_dataset_info(dataset_uns):
  input = work_dir / "dataset_uns.yaml"
  output = work_dir / "dataset_info.json"
  input.write_text(dataset_uns)
  subprocess.run(
    [meta["executable"], "--input", input, "--output", output],
    check=True,
  )
  return json.loads(output.read_text())


print(">> Run get_dataset_info on the original datasets", flush=True)
dataset_uns = (raw / "dataset_uns.yaml").read_text()
original = get_dataset_info(dataset_uns)
# the uns of each dataset, in the same order as the output
datasets_uns = ("\n" + dataset_uns).split("\n- ")[1:]
assert len(datasets_uns) == len(original)

print(">> Run get_dataset_info with several references for the first dataset", flush=True)
first_reference = "  dataset_reference: hrovatin2023delineating\n"
assert dataset_uns.count(first_reference) == 1, "Expected the first dataset to reference 'hrovatin2023delineating'"
assert "  dataset_reference: consortium2022tabula\n" in dataset_uns, "Expected a dataset to reference 'consortium2022tabula'"
dataset_uns = dataset_uns.replace(
  first_reference,
  "  dataset_reference:\n"
  "    - hrovatin2023delineating\n"
  "    - 10.1234/some.doi\n"
  "    - consortium2022tabula\n",
)
modified = get_dataset_info(dataset_uns)

print(">> Check the references", flush=True)
references = {
  dataset["name"]: dataset["references"]
  for dataset in original
}
first = original[0]["name"]
second = next(
  dataset["name"]
  for dataset, uns in zip(original, datasets_uns)
  if "dataset_reference: consortium2022tabula\n" in uns
)
expected = {
  "doi": references[first]["doi"] + ["10.1234/some.doi"] + references[second]["doi"],
  "bibtex": references[first]["bibtex"] + references[second]["bibtex"],
}
assert modified[0]["name"] == first
assert modified[0]["references"] == expected, f"Expected references {expected}, got {modified[0]['references']}"

print("All checks succeeded!", flush=True)
