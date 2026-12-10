from typing import Any
from pathlib import Path
import sys
import os
import re
from openproblems.utils import strip_margin
from openproblems.project import read_nested_yaml, find_project_root

## VIASH START
par = {
  "input": ".",
  "type": "method",
  "language": "python",
  "name": "new_comp",
  "output": "src/methods/new_comp",
  "api_file": "src/api/comp_method.yaml",
  "force": False
}
## VIASH END

def create_config(par, component_type, pretty_name, script_path) -> str:
  general_str = generate_general_info(par, component_type, pretty_name)
  info_str = generate_info(par, component_type, pretty_name)
  resources_str = generate_resources(par, script_path)
  docker_engine = generate_docker_engine(par)

  return strip_margin(f'''\
    |# The API specifies which type of component this is.
    |# It contains specifications for:
    |#   - The input/output files
    |#   - Common parameters
    |#   - A unit test
    |__merge__: {os.path.relpath(par["api_file"], par["output"])}
    |
    |{general_str}
    |
    |
    |{info_str}
    |# Component-specific parameters (optional)
    |# arguments:
    |#   - name: "--n_neighbors"
    |#     type: "integer"
    |#     default: 5
    |#     description: Number of neighbors to use.
    |
    |# Resources required to run the component
    |resources:
    |{resources_str}
    |engines:
    |  # Specifications for the Docker image for this component.
    |{docker_engine}
    |runners:
    |  # This platform allows running the component natively
    |  - type: executable
    |  # Allows turning the component into a Nextflow module / pipeline.
    |  - type: nextflow
    |    directives:
    |      label: [midtime,midmem,midcpu]
    |'''
  )

def generate_general_info(par, component_type, pretty_name) -> str:
  """Generate the general info for a method."""
  str = strip_margin(f'''\
    |# A unique identifier for your component (required).
    |# Can contain only lowercase letters or underscores.
    |name: {par["name"]}
    |''')
  if component_type in ["method", "control_method"]:
    str += strip_margin(f'''\
      |# A relatively short label, used when rendering visualisations (required)
      |label: {pretty_name}
      |# A one sentence summary of how this method works (required). Used when 
      |# rendering summary tables.
      |summary: "FILL IN: A one sentence summary of this method."
      |# A multi-line description of how this component works (required). Used
      |# when rendering reference documentation.
      |description: |
      |  FILL IN: A (multi-line) description of how this method works.
      |''')
    if component_type == "method":
      str += strip_margin(f'''\
        |# references:
        |#   doi: 
        |#     - 10.1000/xx.123456.789
        |#   bibtex:
        |#     - |
        |#       @article{{foo,
        |#         title={{Foo}},
        |#         author={{Bar}},
        |#         journal={{Baz}},
        |#         year={{2024}}
        |#       }}
        |links:
        |  # URL to the documentation for this method (required).
        |  documentation: https://url.to/the/documentation
        |  # URL to the code repository for this method (required).
        |  repository: https://github.com/organisation/repository
        |''')
  return str

def generate_info(par, component_type, pretty_name) -> str:
  """Generate the info for a component."""
  if component_type in ["method", "control_method"]:
    str = strip_margin(f'''\
      |# Metadata for your component
      |info:
      |  # Which normalisation method this component prefers to use (required).
      |  preferred_normalization: log_cp10k
      |''')
    return str
  elif component_type == "metric":
    return strip_margin(f'''\
      |# Metadata for your component
      |info:
      |  metrics:
      |      # A unique identifier for your metric (required).
      |      # Can contain only lowercase letters or underscores.
      |    - name: {par["name"]}
      |      # A relatively short label, used when rendering visualisarions (required)
      |      label: {pretty_name}
      |      # A one sentence summary of how this metric works (required). Used when 
      |      # rendering summary tables.
      |      summary: "FILL IN: A one sentence summary of this metric."
      |      # A multi-line description of how this component works (required). Used
      |      # when rendering reference documentation.
      |      description: |
      |        FILL IN: A (multi-line) description of how this metric works.
      |      # references:
      |      #   doi: 
      |      #     - 10.1000/xx.123456.789
      |      #   bibtex:
      |      #     - |
      |      #       @article{{foo,
      |      #         title={{Foo}},
      |      #         author={{Bar}},
      |      #         journal={{Baz}},
      |      #         year={{2024}}
      |      #       }}
      |      links:
      |        # URL to the documentation for this metric (required).
      |        documentation: https://url.to/the/documentation
      |        # URL to the code repository for this metric (required).
      |        repository: https://github.com/organisation/repository
      |      # The minimum possible value for this metric (required)
      |      min: 0
      |      # The maximum possible value for this metric (required)
      |      max: 1
      |      # Whether a higher value represents a 'better' solution (required)
      |      maximize: true
      |''')
  else:
    return ""


def generate_resources(par, script_path) -> str:
  """Add the script to the resources."""
  if par["language"] == "python":
    type_str = "python_script"
  elif par["language"] == "r":
    type_str = "r_script"

  return strip_margin(f'''\
    |  # The script of your component (required)
    |  - type: {type_str}
    |    path: {script_path}
    |  # Additional resources your script needs (optional)
    |  # - type: file
    |  #   path: weights.pt
    |''')

def generate_docker_engine(par) -> str:
  """Set up the docker engine for Python."""
  if par["language"] == "python":
    image_str = "openproblems/base_python:1"
    setup_type = "python"
    package_example = "numpy<2"
  elif par["language"] == "r":
    image_str = "openproblems/base_r:1"
    setup_type = "r"
    package_example = "tibble"
  return strip_margin(f'''\
    |  - type: docker
    |    image: {image_str}
    |    # Add custom dependencies here (optional). For more information, see
    |    # https://viash.io/reference/config/engines/docker/#setup .
    |    # setup:
    |    #   - type: {setup_type}
    |    #     packages: {package_example}
    |''')

ANNDATA_TYPES = ["h5ad", "anndata_hdf5", "anndata_zarr"]
DATAFRAME_TYPES = ["csv", "tsv", "parquet"]
KEYED_TYPES = ["json", "yaml"]

FILE_EXTENSIONS = {
  "h5ad": "h5ad",
  "anndata_hdf5": "h5ad",
  "anndata_zarr": "anndata.zarr",
  "csv": "csv",
  "tsv": "tsv",
  "parquet": "parquet",
  "json": "json",
  "yaml": "yaml",
  "spatialdata_zarr": "zarr",
}

def get_file_format(arg) -> dict:
  """Get the file format of an argument, as specified in its `.info.format`."""
  info = arg.get("info") or {}
  file_format = info.get("format")
  if file_format is None and info.get("slots"):
    # older API files list the slots of an h5ad file in `.info.slots`
    file_format = {"type": "h5ad", **info["slots"]}
  return file_format or {}

def get_file_args(args, direction):
  return [
    arg for arg in args
    if arg.get("type") == "file"
    and arg.get("direction", "input") == direction
  ]

def set_par_values(config) -> None:
  """Adds values to each of the arguments in a config file."""
  args = config['arguments']
  for argi, arg in enumerate(args):
    key = re.sub("^-*", "", arg['name'])
    extension = FILE_EXTENSIONS.get(get_file_format(arg).get("type"), "h5ad")

    # find value
    if arg.get("type") != "file":
      value = arg.get("default", arg.get("example", "..."))
    elif arg.get("direction", "input") == "input":
      key_strip = key.replace("input_", "")
      value = arg.get("example", f'resources_test/.../{key_strip}.{extension}')
    else:
      key_strip = key.replace("output_", "")
      value = f'{key_strip}.{extension}'

    # store key and value
    config['arguments'][argi]["key"] = key
    config['arguments'][argi]["value"] = value

def get_field_names(file_format) -> list:
  """The names of the fields in the .uns of an AnnData file or the keys of a JSON/YAML file."""
  format_type = file_format.get("type")
  if format_type in ANNDATA_TYPES:
    fields = file_format.get("uns", [])
  elif format_type in KEYED_TYPES:
    fields = file_format.get("keys", [])
  else:
    fields = []
  return [field.get("name") for field in fields]

def find_input_with_field(args, field, preferred_field):
  """Find an input file that contains a field, preferably one that also contains `preferred_field`."""
  candidates = [
    arg for arg in get_file_args(args, "input")
    if field in get_field_names(get_file_format(arg))
  ]
  preferred = [
    arg for arg in candidates
    if preferred_field in get_field_names(get_file_format(arg))
  ]
  return (preferred + candidates + [None])[0]

def get_slot_value(args, group_name, slot, is_metric, language):
  """Create code for the value of a slot of an output file."""
  name = slot["name"]
  if group_name in ["uns", "keys"]:
    if name == "method_id" and not is_metric:
      return "meta['name']" if language == "python" else 'meta[["name"]]'
    if name in ["metric_ids", "metric_values"]:
      return name
    # copy values such as the dataset_id from one of the input files
    source = find_input_with_field(args, name, "method_id" if is_metric else "dataset_id")
    if source is not None:
      is_anndata = get_file_format(source).get("type") in ANNDATA_TYPES
      if language == "python":
        return f"{source['key']}.uns['{name}']" if is_anndata else f"{source['key']}['{name}']"
      else:
        return f'{source["key"]}$uns[["{name}"]]' if is_anndata else f'{source["key"]}[["{name}"]]'
  return f"{group_name}_{name}"

def read_input_python(arg):
  """Create code for reading an input file."""
  key = arg["key"]
  format_type = get_file_format(arg).get("type")
  if format_type in ["h5ad", "anndata_hdf5"]:
    return f"{key} = ad.read_h5ad(par['{key}'])"
  elif format_type == "anndata_zarr":
    return f"{key} = ad.read_zarr(par['{key}'])"
  elif format_type == "csv":
    return f"{key} = pd.read_csv(par['{key}'])"
  elif format_type == "tsv":
    return f"{key} = pd.read_csv(par['{key}'], sep='\\t')"
  elif format_type == "parquet":
    return f"{key} = pd.read_parquet(par['{key}'])"
  elif format_type == "json":
    return f"with open(par['{key}'], 'r') as f:\n  {key} = json.load(f)"
  elif format_type == "yaml":
    return f"with open(par['{key}'], 'r') as f:\n  {key} = yaml.safe_load(f)"
  elif format_type == "spatialdata_zarr":
    return f"{key} = sd.read_zarr(par['{key}'])"
  else:
    return f"# FILL IN: read the file at par['{key}']"

def write_output_python(arg, args, is_metric):
  """Create code for writing an output file."""
  key = arg["key"]
  file_format = get_file_format(arg)
  format_type = file_format.get("type")

  def dict_items(group_name, slots, indent):
    items = []
    for slot in slots:
      value = get_slot_value(args, group_name, slot, is_metric, "python")
      if format_type in KEYED_TYPES and slot["name"] == "metric_values":
        value = f"[float(value) for value in {value}]"
      items.append(f"'{slot['name']}': {value}")
    return f",\n{indent}".join(items)

  def kwargs():
    outer = []
    for group_name, slots in file_format.items():
      if group_name == "type" or not slots:
        continue
      if group_name == "X":
        outer.append("X=X")
      else:
        outer.append(f"{group_name}={{\n    {dict_items(group_name, slots, '    ')}\n  }}")
    return ',\n  '.join(outer)

  if format_type in ANNDATA_TYPES:
    if format_type == "anndata_zarr":
      write_str = f"{key}.write_zarr(par['{key}'])"
    else:
      write_str = f"{key}.write_h5ad(par['{key}'], compression='gzip')"
    return strip_margin(f'''\
      |print("Write {key} AnnData to file", flush=True)
      |{key} = ad.AnnData(
      |  {kwargs()}
      |)
      |{write_str}''')
  elif format_type in DATAFRAME_TYPES:
    if format_type == "csv":
      write_str = f"{key}.to_csv(par['{key}'], index=False)"
    elif format_type == "tsv":
      write_str = f"{key}.to_csv(par['{key}'], sep='\\t', index=False)"
    else:
      write_str = f"{key}.to_parquet(par['{key}'])"
    return strip_margin(f'''\
      |print("Write {key} to file", flush=True)
      |{key} = pd.DataFrame({{
      |  {dict_items("columns", file_format.get("columns", []), '  ')}
      |}})
      |{write_str}''')
  elif format_type in KEYED_TYPES:
    if format_type == "json":
      write_str = f"json.dump({key}, f, indent=2)"
    else:
      write_str = f"yaml.dump({key}, f)"
    return strip_margin(f'''\
      |print("Write {key} to file", flush=True)
      |{key} = {{
      |  {dict_items("keys", file_format.get("keys", []), '  ')}
      |}}
      |with open(par['{key}'], 'w') as f:
      |  {write_str}''')
  elif format_type == "spatialdata_zarr":
    return strip_margin(f'''\
      |print("Write {key} SpatialData to file", flush=True)
      |{key} = sd.SpatialData(
      |  {kwargs()}
      |)
      |{key}.write(par['{key}'])''')
  else:
    return f"# FILL IN: write the output to par['{key}']"

def read_input_r(arg):
  """Create code for reading an input file."""
  key = arg["key"]
  format_type = get_file_format(arg).get("type")
  if format_type in ["h5ad", "anndata_hdf5"]:
    return f'{key} <- anndataR::read_h5ad(par[["{key}"]])'
  elif format_type == "anndata_zarr":
    return f'{key} <- anndataR::read_zarr(par[["{key}"]])'
  elif format_type == "csv":
    return f'{key} <- read.csv(par[["{key}"]])'
  elif format_type == "tsv":
    return f'{key} <- read.delim(par[["{key}"]])'
  elif format_type == "parquet":
    return f'{key} <- arrow::read_parquet(par[["{key}"]])'
  elif format_type == "json":
    return f'{key} <- jsonlite::read_json(par[["{key}"]])'
  elif format_type == "yaml":
    return f'{key} <- yaml::read_yaml(par[["{key}"]])'
  else:
    return f'# FILL IN: read the file at par[["{key}"]]'

def write_output_r(arg, args, is_metric):
  """Create code for writing an output file."""
  key = arg["key"]
  file_format = get_file_format(arg)
  format_type = file_format.get("type")

  def list_items(group_name, slots, indent):
    items = []
    for slot in slots:
      value = get_slot_value(args, group_name, slot, is_metric, "r")
      # make sure vectors of length 1 are written as an array
      if format_type == "json" and slot.get("multiple", False):
        value = f"I({value})"
      elif format_type == "yaml" and slot.get("multiple", False):
        value = f"as.list({value})"
      items.append(f"{slot['name']} = {value}")
    return f",\n{indent}".join(items)

  if format_type in ANNDATA_TYPES:
    outer = []
    for group_name, slots in file_format.items():
      if group_name == "type" or not slots:
        continue
      if group_name == "X":
        outer.append("X = X")
      else:
        constructor = "data.frame" if group_name in ["obs", "var"] else "list"
        outer.append(f"{group_name} = {constructor}(\n    {list_items(group_name, slots, '    ')}\n  )")
    outer_values = ',\n  '.join(outer)
    if format_type == "anndata_zarr":
      write_str = f'{key}$write_zarr(par[["{key}"]])'
    else:
      write_str = f'{key}$write_h5ad(par[["{key}"]], compression = "gzip")'
    return strip_margin(f'''\
      |cat("Write {key} AnnData to file\\n")
      |{key} <- anndataR::AnnData(
      |  {outer_values}
      |)
      |{write_str}''')
  elif format_type in DATAFRAME_TYPES:
    if format_type == "csv":
      write_str = f'write.csv({key}, par[["{key}"]], row.names = FALSE)'
    elif format_type == "tsv":
      write_str = f'write.table({key}, par[["{key}"]], sep = "\\t", row.names = FALSE, quote = FALSE)'
    else:
      write_str = f'arrow::write_parquet({key}, par[["{key}"]])'
    return strip_margin(f'''\
      |cat("Write {key} to file\\n")
      |{key} <- data.frame(
      |  {list_items("columns", file_format.get("columns", []), '  ')}
      |)
      |{write_str}''')
  elif format_type in KEYED_TYPES:
    if format_type == "json":
      write_str = f'jsonlite::write_json({key}, par[["{key}"]], auto_unbox = TRUE, pretty = TRUE, digits = NA)'
    else:
      write_str = f'yaml::write_yaml({key}, par[["{key}"]])'
    return strip_margin(f'''\
      |cat("Write {key} to file\\n")
      |{key} <- list(
      |  {list_items("keys", file_format.get("keys", []), '  ')}
      |)
      |{write_str}''')
  else:
    return f'# FILL IN: write the output to par[["{key}"]]'

def get_python_imports(args):
  """Determine which packages to import for reading and writing the files."""
  format_types = [get_file_format(arg).get("type") for arg in get_file_args(args, "input") + get_file_args(args, "output")]
  imports = []
  if "json" in format_types:
    imports.append("import json")
  if any(format_type in ANNDATA_TYPES for format_type in format_types):
    imports.append("import anndata as ad")
  if any(format_type in DATAFRAME_TYPES for format_type in format_types):
    imports.append("import pandas as pd")
  if "spatialdata_zarr" in format_types:
    imports.append("import spatialdata as sd")
  if "yaml" in format_types:
    imports.append("import yaml")
  return "\n".join(imports)

def create_python_script(par, config, type):
  args = config['arguments']

  # create the arguments of the par string
  par_string = ",\n  ".join(f"'{arg['key']}': '{arg['value']}'" for arg in args)

  # create code for reading the input files
  read_string = "\n".join(
    read_input_python(arg)
    for arg in get_file_args(args, "input")
  )

  # create code for writing the output files
  write_string = "\n\n".join(
    write_output_python(arg, args, type == "metric")
    for arg in get_file_args(args, "output")
  )

  if type == 'metric':
    processing_string = strip_margin(f'''\
      |print('Compute metrics', flush=True)
      |# metric_ids and metric_values can have length > 1
      |# but should be of equal length
      |metric_ids = [ '{par['name']}' ]
      |metric_values = [ 0.5 ]''')
  else:
    processing_string = strip_margin(f'''\
      |print('Preprocess data', flush=True)
      |# ... preprocessing ...
      |
      |print('Train model', flush=True)
      |# ... train model ...
      |
      |print('Generate predictions', flush=True)
      |# ... generate predictions ...''')

  script = strip_margin(f'''\
    |{get_python_imports(args)}
    |
    |## VIASH START
    |# Note: this section is auto-generated by viash at runtime. To edit it, make changes
    |# in config.vsh.yaml and then run `viash config inject config.vsh.yaml`.
    |par = {{
    |  {par_string}
    |}}
    |meta = {{
    |  'name': '{par["name"]}'
    |}}
    |## VIASH END
    |
    |print('Reading input files', flush=True)
    |{read_string}
    |
    |{processing_string}
    |
    |{write_string}
    |''')

  return script.lstrip("\n")

def create_r_script(par, api_spec, type):
  args = api_spec['arguments']

  # create the arguments of the par string
  par_string = ",\n  ".join(f'{arg["key"]} = "{arg["value"]}"' for arg in args)

  # create code for reading the input files
  read_string = "\n".join(
    read_input_r(arg)
    for arg in get_file_args(args, "input")
  )

  # create code for writing the output files
  write_string = "\n\n".join(
    write_output_r(arg, args, type == "metric")
    for arg in get_file_args(args, "output")
  )

  if type == 'metric':
    processing_string = strip_margin(f'''\
      |cat("Compute metrics\\n")
      |# metric_ids and metric_values can have length > 1
      |# but should be of equal length
      |metric_ids <- c("{par['name']}")
      |metric_values <- c(0.5)''')
  else:
    processing_string = strip_margin(f'''\
      |cat("Preprocess data\\n")
      |# ... preprocessing ...
      |
      |cat("Train model\\n")
      |# ... train model ...
      |
      |cat("Generate predictions\\n")
      |# ... generate predictions ...''')

  script = strip_margin(f'''\
    |## VIASH START
    |par <- list(
    |  {par_string}
    |)
    |meta <- list(
    |  name = "{par["name"]}"
    |)
    |## VIASH END
    |
    |cat("Reading input files\\n")
    |{read_string}
    |
    |{processing_string}
    |
    |{write_string}
    |''')

  return script

def main(par):
  ####### CHECK INPUTS #######
  print("Check inputs", flush=True)
  assert re.fullmatch("[a-z][a-z0-9_]*", par["name"]), "Name should match the regular expression '[a-z][a-z0-9_]*'. Example: 'my_component'."
  assert len(par['name']) <= 50, "Method name should be at most 50 characters."

  pretty_name = re.sub("_", " ", par['name']).title()

  ####### CHECK LANGUAGE #######
  print("Check language", flush=True)
  # check language and determine script path
  if par["language"] == "python":
    script_path = "script.py"
  elif par["language"] == "r":
    script_path = "script.R"
  else:
    sys.exit(f"Unrecognized language parameter '{par['language']}'.")

  ## FIND PROJECT ROOT
  # only needed when --api_file or --output are not specified
  project_dir = find_project_root(par["input"])

  def get_project_dir(argument):
    if project_dir is None:
      sys.exit(strip_margin(f"""\
        |Error: Could not find the root of the project.
        |  Reason: There is no '_viash.yaml' in '{par["input"]}' or any of its parent directories.
        |  Use --input to specify the root of the project, or specify {argument}."""))
    return Path(project_dir)

  def display_path(path):
    if project_dir is None:
      return path
    try:
      return path.absolute().relative_to(project_dir)
    except ValueError:
      return path

  ## CHECK API FILE
  print("Check API file", flush=True)
  if par["api_file"]:
    api_file = Path(par["api_file"])
  elif par["type"]:
    api_file = get_project_dir("--api_file") / "src" / "api" / f"comp_{par['type']}.yaml"
  else:
    sys.exit("Error: Either --type or --api_file must be specified.")

  if not api_file.exists():
    comp_types = [x.with_suffix("").name.removeprefix("comp_") for x in api_file.parent.glob("**/comp_*.y*ml")]
    list.sort(comp_types)
    sys.exit(strip_margin(f"""\
      |Error: Invalid {"--api_file" if par["api_file"] else "--type"} argument.
      |  Reason: Could not find API file at '{display_path(api_file)}'.
      |  Possible values for --type: {', '.join(comp_types)}."""))

  ## READ API FILE
  print("Read API file", flush=True)
  api = read_nested_yaml(api_file)
  comp_type = api.get("info", {}).get("type", {})
  if not comp_type:
    sys.exit(strip_margin(f"""\
      |Error: API file is incorrectly formatted.
      |  Reason: Could not find component type at `.info.type`.'
      |  Please fix the formatting of the API file."""))

  ####### CHECK OUTPUT DIR #######
  print("Check output dir", flush=True)
  if par["output"]:
    out_dir = Path(par["output"])
  else:
    out_dir = get_project_dir("--output") / "src" / f"{par['type'] or comp_type}s" / par["name"]

  # the config refers to the API file relative to the output dir
  par = {**par, "api_file": str(api_file), "output": str(out_dir)}

  config_file = out_dir / "config.vsh.yaml"
  script_file = out_dir / script_path
  existing_files = [f"'{file}'" for file in [config_file, script_file] if file.exists()]
  if existing_files and not par["force"]:
    sys.exit(strip_margin(f"""\
      |Error: The component already exists.
      |  Reason: Found {' and '.join(existing_files)}.
      |  Use --force to overwrite the existing files."""))

  ####### CREATE CONFIG #######
  print("Create config", flush=True)

  # get config template
  config_str = create_config(par, comp_type, pretty_name, script_path)

  ####### CREATE SCRIPT #######
  print("Create script", flush=True)

  # set reasonable values
  set_par_values(api)

  if par["language"] == "python":
    script_out = create_python_script(par, api, comp_type)

  if par["language"] == "r":
    script_out = create_r_script(par, api, comp_type)

  ####### WRITE FILES #######
  print("Write files", flush=True)
  out_dir.mkdir(parents=True, exist_ok=True)

  with open(config_file, "w") as f:
    f.write(config_str)

  with open(script_file, "w") as f:
    f.write(script_out)

  print("Done!", flush=True)


if __name__ == "__main__":
  main(par)