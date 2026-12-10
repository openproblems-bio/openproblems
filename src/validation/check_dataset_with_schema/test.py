import sys
import re
import pytest
import json
import subprocess

## VIASH START
## VIASH END


def make_dataset():
  """A small AnnData with raw counts and a dataset id. The component only checks whether
  the slots in the schema are present, so random values are enough."""
  import anndata as ad
  import numpy as np
  import scipy.sparse

  rng = np.random.default_rng(123)
  counts = rng.poisson(2, size=(50, 20)).astype(np.int32)
  return ad.AnnData(
    X=np.log1p(counts).astype(np.float32),
    layers={"counts": scipy.sparse.csr_matrix(counts)},
    uns={"dataset_id": "synthetic"},
  )


@pytest.fixture
def input_h5ad(tmp_path):
  path = tmp_path / "dataset.h5ad"
  make_dataset().write_h5ad(path)
  return str(path)


@pytest.fixture
def input_zarr(tmp_path):
  path = tmp_path / "dataset.anndata.zarr"
  make_dataset().write_zarr(path)
  return str(path)

@pytest.fixture
def schema(tmp_path):
  schema = tmp_path / "schema.yaml"
  schema.write_text("""
type: file
description: "A preprocessed dataset"
example: "preprocessed.h5ad"
label: "Preprocessed dataset"
info:
  format:
    type: h5ad
    layers: 
      - type: integer
        name: counts
        description: Raw counts
        required: true
    uns:
      - type: string
        name: dataset_id
        description: "A unique identifier for the dataset"
        required: true
""")
  return schema

@pytest.fixture
def error_schema(tmp_path):
  schema = tmp_path / "schema.yaml"
  schema.write_text("""
type: file
description: "A preprocessed dataset"
example: "preprocessed.h5ad"
label: "Preprocessed dataset"
info:
  format:
    type: h5ad
    X:
      type: double
      description: Normalized expression values
      required: true
    layers: 
      - type: integer
        name: counts
        description: Raw counts
        required: true
    uns:
      - type: string
        name: dataset_id
        description: "A unique identifier for the dataset"
        required: true
      - type: string
        name: error_test
        description: "A made up uns variable to test if error is picked up"
        required: true
  """)
  return schema

def test_run(run_component, tmp_path, schema, input_h5ad):
  output_path = tmp_path / "checks.json"

  run_component([
    "--input", input_h5ad,
    "--schema", str(schema),
    "--stop_on_error", "true",
    "--output", str(output_path)
  ])

  assert output_path.exists(), "Output path does not exist"

  with open(output_path, "r") as f:
    out = json.load(f)
  assert out["exit_code"] == 0
  assert out["data_schema"] == "ok"

def test_run_zarr(run_component, tmp_path, schema, input_zarr):
  schema.write_text(schema.read_text().replace("type: h5ad", "type: anndata_zarr"))

  output_path = tmp_path / "checks.json"

  run_component([
    "--input", input_zarr,
    "--schema", str(schema),
    "--stop_on_error", "true",
    "--output", str(output_path)
  ])

  assert output_path.exists(), "Output path does not exist"

  with open(output_path, "r") as f:
    out = json.load(f)
  assert out["exit_code"] == 0
  assert out["data_schema"] == "ok"

def test_error(run_component, tmp_path, error_schema, input_h5ad):
  output_checks = tmp_path / "checks.json"

  with pytest.raises(subprocess.CalledProcessError) as err:
    run_component([
      "--input", input_h5ad,
      "--schema", str(error_schema),
      "--stop_on_error", "true",
      "--output", str(output_checks)
    ])
  assert err.value.returncode > 0

  assert output_checks.exists(), "Output checks file does not exist"

  with open(output_checks, "r") as f:
      out = json.load(f)
      assert out["exit_code"] > 0
      assert out["data_schema"] == "not ok"
      assert out["error"] == {"uns": ["error_test"]}


if __name__ == "__main__":
  sys.exit(pytest.main([__file__]))
