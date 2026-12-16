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
  import pandas as pd
  import scipy.sparse

  rng = np.random.default_rng(123)
  counts = rng.poisson(2, size=(50, 20)).astype(np.int32)
  obs = pd.DataFrame(
    {"batch": pd.Categorical(rng.choice(["a", "b"], size=50))},
    index=pd.Index([f"cell_{i}" for i in range(50)], name="cell_id"),
  )
  return ad.AnnData(
    X=np.log1p(counts).astype(np.float32),
    obs=obs,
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
    obs:
      - type: string
        name: batch
        description: Batch information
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
    obs:
      - type: string
        name: batch
        description: Batch information
        required: true
      - type: string
        name: cell_id
        description: "The name of the index, which is not a column"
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
    obsm:
      - type: double
        name: X_pca
        description: "A slot the dataset does not have at all"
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

def check_error(run_component, tmp_path, error_schema, input):
  output_checks = tmp_path / "checks.json"

  with pytest.raises(subprocess.CalledProcessError) as err:
    run_component([
      "--input", input,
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
      assert out["error"] == {"obs": ["cell_id"], "uns": ["error_test"], "obsm": ["X_pca"]}

def test_error(run_component, tmp_path, error_schema, input_h5ad):
  check_error(run_component, tmp_path, error_schema, input_h5ad)

def test_error_zarr(run_component, tmp_path, error_schema, input_zarr):
  error_schema.write_text(error_schema.read_text().replace("type: h5ad", "type: anndata_zarr"))
  check_error(run_component, tmp_path, error_schema, input_zarr)


if __name__ == "__main__":
  sys.exit(pytest.main([__file__]))
