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
