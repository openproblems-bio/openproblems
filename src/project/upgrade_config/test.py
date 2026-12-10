from openproblems.utils import strip_margin
from os import path
import subprocess
import yaml

test_data = strip_margin(f'''\
    |functionality:
    |  name: "phate"
    |  info:
    |    label: PHATE
    |    summary: Preservating trajectories in a dataset by using heat diffusion potential.
    |    description: |
    |      PHATE uses the potential of heat diffusion to preserve trajectories in a dataset via a diffusion process
    |    reference: "moon2019visualizing"
    |    repository_url: "https://github.com/KrishnaswamyLab/PHATE"
    |    documentation_url: "https://github.com/KrishnaswamyLab/PHATE#readme"
    |    preferred_normalization: sqrt_cp10k
    |  # component specific arguments
    |  arguments:
    |    - name: '--n_pca_dims'
    |      type: integer
    |      description: Number of principal components of PCA to use.
    |  resources:
    |    - type: python_script
    |      path: script.py
    |platforms:
    |  - type: docker
    |    image: ghcr.io/openproblems-bio/base_python:1.0.4
    |  - type: nextflow
    |    directives: 
    |      label: [midtime, highmem, highcpu]
    |'''
)

def upgrade_config(config_str, name):
    input = f"{name}_input.vsh.yaml"
    with open(input, "w") as file:
        file.write(config_str)

    output = f"{name}_output.vsh.yaml"

    cmd = [
        meta['executable'],
        '--input', input,
        '--output', output
    ]

    print(f'>> Running the script on the {name} config', flush=True)
    out = subprocess.run(cmd, stderr=subprocess.STDOUT)

    if out.returncode:
        print(f"script: '{cmd}' exited with an error.")
        exit(out.returncode)

    print('>> Checking whether output files exist', flush=True)
    assert path.exists(output), "Output file does not exist"

    with open(output) as f:
        return yaml.safe_load(f)

conf_data = upgrade_config(test_data, "full")

print('>> Checking file contents', flush=True)
assert "functionality" not in conf_data, ".functionality not removed"
assert "platforms" not in conf_data, ".platforms not removed"
assert conf_data["name"] == "phate"
assert conf_data["label"] == "PHATE"
assert conf_data["references"] == {"bibtex": "moon2019visualizing"}
assert conf_data["links"] == {
    "repository": "https://github.com/KrishnaswamyLab/PHATE",
    "documentation": "https://github.com/KrishnaswamyLab/PHATE#readme"
}
assert conf_data["info"] == {"preferred_normalization": "sqrt_cp10k"}
assert conf_data["engines"] == [{"type": "docker", "image": "ghcr.io/openproblems-bio/base_python:1.0.4"}]
assert conf_data["runners"] == [
    {"type": "executable"},
    {"type": "nextflow", "directives": {"label": ["midtime", "highmem", "highcpu"]}}
]

# without .functionality.info and .platforms
conf_data = upgrade_config(strip_margin(f'''\
    |__merge__: ../../api/comp_method.yaml
    |functionality:
    |  name: foo
    |  resources:
    |    - type: python_script
    |      path: script.py
    |'''), "minimal")

print('>> Checking file contents', flush=True)
assert conf_data["__merge__"] == "../../api/comp_method.yaml"
assert conf_data["name"] == "foo"
assert "label" not in conf_data
assert conf_data["resources"] == [{"type": "python_script", "path": "script.py"}]
assert conf_data["engines"] == []
assert conf_data["runners"] == [{"type": "executable"}]

# already in the viash 0.9 format
config_09 = strip_margin(f'''\
    |__merge__: ../../api/comp_method.yaml
    |name: bar
    |label: Bar
    |resources:
    |  - type: python_script
    |    path: script.py
    |engines:
    |  - type: docker
    |    image: openproblems/base_python:1
    |runners:
    |  - type: executable
    |  - type: nextflow
    |''')
conf_data = upgrade_config(config_09, "v0.9")

print('>> Checking file contents', flush=True)
assert conf_data == yaml.safe_load(config_09), "A config in the 0.9 format should not be changed"

print('All checks succeeded!', flush=True)
