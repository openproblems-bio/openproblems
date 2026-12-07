import subprocess
from os import path
from pathlib import Path
import yaml

## VIASH START
meta = {
    'executable': 'foo'
}
## VIASH END

task_template = "/opt/task_template"
output_path = f"{task_template}/src/methods/test_method"

assert path.exists(task_template), "Task template does not exist"

cmd = [
    meta['executable'],
    '--type', 'method',
    '--name', 'test_method',
    '--language', 'python',
    '--api_file', 'src/api/comp_method.yaml',
    '--output', 'src/methods/test_method'
]

print('>> Running the script as test', flush=True)
out = subprocess.run(cmd, stderr=subprocess.STDOUT, cwd=task_template)

if out.stdout:
    print(out.stdout)

if out.returncode:
    print(f"script: '{cmd}' exited with an error.")
    exit(out.returncode)

print('>> Checking whether output files exist', flush=True)
assert path.exists(output_path), "Output dir does not exist"

conf_f = path.join(output_path, 'config.vsh.yaml')
assert path.exists(conf_f), "Config file does not exist"

script_f = path.join(output_path, "script.py")
assert path.exists(script_f), "Script file does not exist"

print('>> Checking file contents', flush=True)
with open(conf_f) as f:
    conf_data = yaml.safe_load(f)

assert conf_data['name'] == 'test_method', "Name should be equal to 'test_method'"

# A second invocation must preserve edits to both generated files.
files = [Path(conf_f), Path(script_f)]
edited_contents = [file.read_text() + "\n# Manual edit\n" for file in files]
for file, contents in zip(files, edited_contents):
    file.write_text(contents)

repeat = subprocess.run(cmd, cwd=task_template, capture_output=True, text=True)
assert repeat.returncode != 0, 'Repeated command unexpectedly succeeded'
assert 'already exists' in repeat.stderr, repeat.stderr
assert [file.read_text() for file in files] == edited_contents

print('All checks succeeded!', flush=True)

