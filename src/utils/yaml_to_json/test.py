import sys
import json
import subprocess
import pytest

## VIASH START
## VIASH END


def test_convert(run_component, tmp_path):
  input_path = tmp_path / "task_info.yaml"
  input_path.write_text("""
task_id: denoising
date_created: 2024-05-01
last_updated: 2024-05-01 10:30:00
authors:
  - name: Foo
    roles: [author, maintainer]
version: 1.0
""")
  output_path = tmp_path / "task_info.json"

  run_component([
    "--input", str(input_path),
    "--output", str(output_path),
  ])

  assert output_path.exists(), "Output file does not exist"
  with open(output_path, "r") as f:
    out = json.load(f)
  assert out == {
    "task_id": "denoising",
    "date_created": "2024-05-01",
    "last_updated": "2024-05-01T10:30:00",
    "authors": [{"name": "Foo", "roles": ["author", "maintainer"]}],
    "version": 1.0,
  }


def test_unserializable_value(run_component, tmp_path):
  # a set has no JSON equivalent
  input_path = tmp_path / "input.yaml"
  input_path.write_text("""
foo: !!set {a, b}
""")
  output_path = tmp_path / "output.json"

  with pytest.raises(subprocess.CalledProcessError) as err:
    run_component([
      "--input", str(input_path),
      "--output", str(output_path),
    ])
  assert err.value.returncode > 0

  assert not output_path.exists(), "A failed conversion should not leave an output file"


if __name__ == "__main__":
  sys.exit(pytest.main([__file__]))
