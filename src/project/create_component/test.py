import sys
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


def test_python_method(project):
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
  assert (output_path / "script.py").exists(), "Script file does not exist"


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
