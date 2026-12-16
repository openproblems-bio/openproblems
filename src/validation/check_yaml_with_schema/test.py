import sys
import shutil
import subprocess
from pathlib import Path
import pytest

## VIASH START
meta = {
  "resources_dir": "src/validation/check_yaml_with_schema"
}
## VIASH END

schemas_dir = Path(meta["resources_dir"]) / "schemas"

method_config = """
__merge__: ../../api/comp_method.yaml
name: logistic_regression
label: Logistic Regression
summary: "Logistic Regression with 100-dimensional PCA coordinates."
description: |
  Logistic Regression estimates parameters of a logistic function for
  multivariate classification tasks.
references:
  doi: 10.1002/9781118548387
links:
  repository: https://github.com/scikit-learn/scikit-learn
  documentation: https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.LogisticRegression.html
info:
  preferred_normalization: log_cp10k
arguments:
  - name: "--inverse_regularization_strength"
    type: double
    default: 1.0
    description: Inverse of the regularization strength.
resources:
  - type: python_script
    path: script.py
engines:
  - type: docker
    image: openproblems/base_python:1
    setup:
      - type: python
        packages: scikit-learn
runners:
  - type: executable
  - type: nextflow
    directives:
      label: [midtime, midmem, lowcpu]
"""

file_format = """
type: file
example: "resources_test/task_template/cxg_mouse_pancreas_atlas/prediction.anndata.zarr"
label: "Predicted data"
summary: A predicted dataset as output by a method.
info:
  format:
    type: anndata_zarr
    obs:
      - type: string
        name: label_pred
        description: Predicted labels for the test cells.
        required: true
"""


@pytest.fixture
def method_yaml(tmp_path):
  path = tmp_path / "config.vsh.yaml"
  path.write_text(method_config)
  return path


@pytest.fixture
def invalid_method_yaml(tmp_path):
  path = tmp_path / "invalid.vsh.yaml"
  # the label is required
  path.write_text(method_config.replace("label: Logistic Regression\n", ""))
  return path


def test_task_method(run_component, method_yaml):
  run_component([
    "--input", str(method_yaml),
    "--schema", str(schemas_dir / "task_method.yaml"),
  ])


def test_api_file_format(run_component, tmp_path):
  input_path = tmp_path / "file_prediction.yaml"
  input_path.write_text(file_format)
  run_component([
    "--input", str(input_path),
    "--schema", str(schemas_dir / "api_file_format.yaml"),
  ])


def test_invalid(run_component, invalid_method_yaml):
  with pytest.raises(subprocess.CalledProcessError) as err:
    run_component([
      "--input", str(invalid_method_yaml),
      "--schema", str(schemas_dir / "task_method.yaml"),
    ])
  assert err.value.returncode > 0
  assert "'label' is a required property" in err.value.stdout.decode()


def test_schema_without_siblings(run_component, method_yaml, tmp_path):
  # when run with Nextflow, the files referenced by the schema are not staged
  staged_dir = tmp_path / "staged"
  staged_dir.mkdir()
  schema = shutil.copy(schemas_dir / "task_method.yaml", staged_dir / "task_method.yaml")
  run_component([
    "--input", str(method_yaml),
    "--schema", str(schema),
  ])


if __name__ == "__main__":
  sys.exit(pytest.main([__file__]))
