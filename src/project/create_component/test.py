import sys
import re
import json
import shutil
import subprocess
from pathlib import Path
import pytest
import yaml

## VIASH START
meta = {
  'executable': 'target/executable/project/create_component/create_component'
}
## VIASH END

task_template = Path("/opt/task_template")


@pytest.fixture
def project(tmp_path):
  """A fresh copy of the task template."""
  assert task_template.exists(), "Task template does not exist"
  path = tmp_path / "task_template"
  shutil.copytree(task_template, path, ignore=shutil.ignore_patterns(".git"))
  return path


def run(args, cwd):
  out = subprocess.run(
    [meta['executable']] + args,
    cwd=cwd,
    stdout=subprocess.PIPE,
    stderr=subprocess.STDOUT,
    text=True
  )
  print(out.stdout, flush=True)
  return out


def read_yaml(path):
  with open(path) as f:
    return yaml.safe_load(f)


def write_anndata_zarr(path, uns):
  import anndata as ad
  import numpy as np
  import pandas as pd
  ad.AnnData(
    X=np.zeros((4, 3)),
    obs=pd.DataFrame(index=[f"cell_{i}" for i in range(4)]),
    uns=uns
  ).write_zarr(path)


def run_generated_script(script_path, par, name, insert_after=None):
  """Run a generated Python script. `insert_after` is a tuple (line, code) to fill in the
  missing code after a line of the script."""
  script = script_path.read_text()
  if insert_after:
    line, code = insert_after
    assert line in script
    script = script.replace(line, f"{line}\n{code}")
  script = re.sub(
    r"## VIASH START.*## VIASH END",
    lambda _: f"par = {par!r}\nmeta = {{'name': {name!r}}}",
    script,
    flags=re.S
  )
  subprocess.run([sys.executable, "-c", script], check=True)


def test_python_method(project, tmp_path):
  out = run([
    '--type', 'method',
    '--name', 'test_method',
    '--language', 'python',
    '--api_file', 'src/api/comp_method.yaml',
    '--output', 'src/methods/test_method'
  ], cwd=project)
  assert out.returncode == 0

  output_path = project / "src/methods/test_method"
  config = read_yaml(output_path / "config.vsh.yaml")
  assert config['name'] == 'test_method'

  script_path = output_path / "script.py"
  script = script_path.read_text()
  assert "'input_train': 'resources_test/task_template/cxg_mouse_pancreas_atlas/train.anndata.zarr'" in script
  assert "input_train = ad.read_zarr(par['input_train'])" in script
  assert "output.write_zarr(par['output'])" in script

  # run the script, after filling in the predictions
  write_anndata_zarr(tmp_path / "train.zarr", {"dataset_id": "ds", "normalization_id": "norm"})
  write_anndata_zarr(tmp_path / "test.zarr", {"dataset_id": "ds", "normalization_id": "norm"})
  run_generated_script(
    script_path,
    {
      "input_train": str(tmp_path / "train.zarr"),
      "input_test": str(tmp_path / "test.zarr"),
      "output": str(tmp_path / "prediction.zarr")
    },
    name="test_method",
    insert_after=("# ... generate predictions ...", "obs_label_pred = ['a'] * input_test.n_obs")
  )

  import anndata as ad
  prediction = ad.read_zarr(tmp_path / "prediction.zarr")
  assert list(prediction.obs["label_pred"]) == ["a"] * 4
  assert dict(prediction.uns) == {"dataset_id": "ds", "normalization_id": "norm", "method_id": "test_method"}


def test_python_metric(project, tmp_path):
  out = run([
    '--type', 'metric',
    '--name', 'test_metric',
    '--language', 'python'
  ], cwd=project)
  assert out.returncode == 0

  script_path = project / "src/metrics/test_metric/script.py"
  script = script_path.read_text()
  assert "input_prediction = ad.read_zarr(par['input_prediction'])" in script
  assert "json.dump(output, f, indent=2)" in script

  write_anndata_zarr(tmp_path / "solution.zarr", {"dataset_id": "ds", "normalization_id": "norm"})
  write_anndata_zarr(tmp_path / "prediction.zarr", {"dataset_id": "ds", "normalization_id": "norm", "method_id": "some_method"})
  run_generated_script(
    script_path,
    {
      "input_solution": str(tmp_path / "solution.zarr"),
      "input_prediction": str(tmp_path / "prediction.zarr"),
      "output": str(tmp_path / "score.json")
    },
    name="test_metric"
  )

  with open(tmp_path / "score.json") as f:
    score = json.load(f)
  assert score == {
    "dataset_id": "ds",
    "normalization_id": "norm",
    "method_id": "some_method",
    "metric_ids": ["test_metric"],
    "metric_values": [0.5]
  }


def test_r_scripts(project):
  for comp_type in ["method", "metric"]:
    out = run([
      '--type', comp_type,
      '--name', f'test_{comp_type}',
      '--language', 'r'
    ], cwd=project)
    assert out.returncode == 0

  script = (project / "src/methods/test_method/script.R").read_text()
  assert 'input_train <- anndataR::read_zarr(par[["input_train"]])' in script
  assert 'label_pred = obs_label_pred' in script
  assert 'dataset_id = input_train$uns[["dataset_id"]]' in script
  assert 'method_id = meta[["name"]]' in script
  assert 'output$write_zarr(par[["output"]])' in script

  script = (project / "src/metrics/test_metric/script.R").read_text()
  assert 'input_prediction <- anndataR::read_zarr(par[["input_prediction"]])' in script
  assert 'method_id = input_prediction$uns[["method_id"]]' in script
  assert 'metric_ids = I(metric_ids)' in script
  assert 'jsonlite::write_json(output, par[["output"]]' in script


def test_h5ad(project):
  # use h5ad files instead of zarr
  for file in (project / "src/api").glob("file_*.yaml"):
    file.write_text(file.read_text().replace("type: anndata_zarr", "type: h5ad"))

  for language in ["python", "r"]:
    out = run([
      '--type', 'method',
      '--name', f'test_{language}',
      '--language', language
    ], cwd=project)
    assert out.returncode == 0

  script = (project / "src/methods/test_python/script.py").read_text()
  assert "'output': 'output.h5ad'" in script
  assert "input_train = ad.read_h5ad(par['input_train'])" in script
  assert "output.write_h5ad(par['output'], compression='gzip')" in script

  script = (project / "src/methods/test_r/script.R").read_text()
  assert 'input_train <- anndataR::read_h5ad(par[["input_train"]])' in script
  assert 'output$write_h5ad(par[["output"]], compression = "gzip")' in script


@pytest.mark.parametrize("comp_type", ["method", "control_method", "metric", "data_processor"])
def test_config_per_type(project, comp_type):
  out = run([
    '--type', comp_type,
    '--name', 'new_comp',
    '--api_file', f'src/api/comp_{comp_type}.yaml',
    '--output', f'src/{comp_type}s/new_comp'
  ], cwd=project)
  assert out.returncode == 0

  config = read_yaml(project / f"src/{comp_type}s/new_comp/config.vsh.yaml")
  assert config['name'] == 'new_comp'
  assert config['__merge__'] == f'../../api/comp_{comp_type}.yaml'
  if comp_type in ["method", "control_method"]:
    assert config['info']['preferred_normalization'] == 'log_cp10k'
  elif comp_type == "metric":
    assert config['info']['metrics'][0]['name'] == 'new_comp'
  else:
    assert 'info' not in config


def test_input(project, tmp_path):
  # run from outside the project, the default paths are relative to --input
  out = run([
    '--input', str(project),
    '--type', 'control_method',
    '--name', 'new_control'
  ], cwd=tmp_path)
  assert out.returncode == 0

  output_path = project / "src/control_methods/new_control"
  config = read_yaml(output_path / "config.vsh.yaml")
  assert config['__merge__'] == '../../api/comp_control_method.yaml'
  assert (output_path / "script.py").exists()


def test_invalid_type(project):
  out = run([
    '--input', str(project),
    '--type', 'foo',
    '--name', 'new_comp'
  ], cwd=project)
  assert out.returncode != 0
  assert "Could not find API file at 'src/api/comp_foo.yaml'" in out.stdout
  assert "control_method, data_processor, method, metric" in out.stdout


def test_no_project(tmp_path):
  out = run([
    '--input', str(tmp_path),
    '--type', 'method',
    '--name', 'new_comp'
  ], cwd=tmp_path)
  assert out.returncode != 0
  assert "Could not find the root of the project" in out.stdout


def test_existing_component(project):
  args = [
    '--type', 'method',
    '--name', 'logistic_regression',
    '--api_file', 'src/api/comp_method.yaml',
    '--output', 'src/methods/logistic_regression'
  ]
  output_path = project / "src/methods/logistic_regression"
  config_before = (output_path / "config.vsh.yaml").read_text()
  script_before = (output_path / "script.py").read_text()

  out = run(args, cwd=project)
  assert out.returncode != 0, "An existing component should not be overwritten"
  assert "--force" in out.stdout
  assert (output_path / "config.vsh.yaml").read_text() == config_before
  assert (output_path / "script.py").read_text() == script_before

  out = run(args + ['--force'], cwd=project)
  assert out.returncode == 0
  assert (output_path / "config.vsh.yaml").read_text() != config_before
  assert (output_path / "script.py").read_text() != script_before


@pytest.mark.parametrize("name", ["myMetric-Bad!", "my_metric!", "Metric", "1metric"])
def test_invalid_name(project, name):
  out = run([
    '--type', 'metric',
    '--name', name,
    '--api_file', 'src/api/comp_metric.yaml',
    '--output', 'src/metrics/new_metric'
  ], cwd=project)
  assert out.returncode != 0, f"Name '{name}' should be rejected"
  assert not (project / "src/metrics/new_metric").exists()


if __name__ == "__main__":
  sys.exit(pytest.main([__file__]))
