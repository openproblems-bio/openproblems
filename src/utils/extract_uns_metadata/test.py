import sys
import pytest
import yaml

## VIASH START
## VIASH END


def make_dataset():
  """A small AnnData with a value in every slot. The component only looks at the
  structure of the slots and at the values in uns, so random values are enough."""
  import anndata as ad
  import numpy as np
  import pandas as pd
  import scipy.sparse

  rng = np.random.default_rng(123)
  n_obs, n_vars = 50, 20
  counts = rng.poisson(2, size=(n_obs, n_vars)).astype(np.int32)
  return ad.AnnData(
    X=np.log1p(counts).astype(np.float32),
    layers={"counts": scipy.sparse.csr_matrix(counts)},
    obs=pd.DataFrame(
      {
        "celltype": pd.Categorical(rng.choice(["acinar", "beta"], n_obs)),
        "batch": pd.Categorical(rng.choice(["b1", "b2"], n_obs)),
      },
      index=[f"cell_{i}" for i in range(n_obs)],
    ),
    var=pd.DataFrame(
      {"feature_name": [f"GENE{i}" for i in range(n_vars)]},
      index=[f"gene_{i}" for i in range(n_vars)],
    ),
    obsm={"X_pca": rng.normal(size=(n_obs, 5))},
    obsp={"knn_connectivities": scipy.sparse.random(n_obs, n_obs, density=0.1, format="csr", random_state=123)},
    uns={
      "dataset_id": "synthetic",
      "dataset_organism": "homo_sapiens",
      "normalization_id": "log_cp10k",
      "short_list": ["a", "b", "c"],
      "long_list": list(range(150)),
      "dict": {"a": 1, "b": "two"},
    },
  )


@pytest.fixture
def input_h5ad(tmp_path):
  path = tmp_path / "dataset.h5ad"
  make_dataset().write_h5ad(path)
  return path


@pytest.fixture
def input_zarr(tmp_path):
  path = tmp_path / "dataset.anndata.zarr"
  make_dataset().write_zarr(path)
  return path


def write_schema(tmp_path, format_type):
  schema = {
    "type": "file",
    "label": "Raw dataset",
    "summary": "An unprocessed dataset as output by a dataset loader.",
    "description": "This dataset contains raw counts and metadata as output by a dataset loader.",
    "info": {
      "format": {
        "type": format_type,
        "layers": [
          {"type": "integer", "name": "counts", "description": "Raw counts", "required": True}
        ],
        "obs": [
          {
            "type": "string",
            "name": "celltype",
            "description": "Classification of the cell type based on its characteristics and function within the tissue or organism.",
            "required": True,
          }
        ],
      }
    },
  }
  path = tmp_path / "file_raw.yaml"
  path.write_text(yaml.dump(schema))
  return path


def check_output(output_path):
  assert output_path.exists(), "Output path does not exist"
  with open(output_path, "r") as f:
    out = yaml.safe_load(f)

  uns = out["uns"]
  assert uns["dataset_id"] == "synthetic"
  assert uns["short_list"] == ["a", "b", "c"]
  assert uns["dict"] == {"a": 1, "b": "two"}
  assert "long_list" not in uns, "Lists longer than uns_length_cutoff should be left out"
  assert uns["file_size"] > 0

  structure = out["structure"]
  assert structure["X"][0]["shape"] == [50, 20]
  counts = next(x for x in structure["layers"] if x["name"] == "counts")
  assert counts["type"] == "sparsematrix"
  assert counts["description"] == "Raw counts", "Info from the schema should be copied"
  assert [x["name"] for x in structure["obsm"]] == ["X_pca"]
  assert [x["name"] for x in structure["obsp"]] == ["knn_connectivities"]
  return out


def test_run_h5ad(run_component, input_h5ad, tmp_path):
  output_path = tmp_path / "meta.yaml"

  run_component([
    "--input", str(input_h5ad),
    "--schema", str(write_schema(tmp_path, "h5ad")),
    "--output", str(output_path),
  ])

  check_output(output_path)


def test_run_zarr(run_component, input_zarr, tmp_path):
  output_path = tmp_path / "meta.yaml"

  run_component([
    "--input", str(input_zarr),
    "--schema", str(write_schema(tmp_path, "anndata_zarr")),
    "--output", str(output_path),
  ])

  check_output(output_path)


if __name__ == "__main__":
  sys.exit(pytest.main([__file__]))
