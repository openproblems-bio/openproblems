import functools
import jsonschema
import yaml
from pathlib import Path
from urllib.parse import unquote, urlparse
from referencing import Registry, Resource
from referencing.exceptions import NoSuchResource
from referencing.jsonschema import DRAFT7

## VIASH START
par = {
  'input': 'src/methods/logistic_regression/config.vsh.yaml',
  'schema': 'common/schemas/task_method.yaml'
}
meta = {
  'resources_dir': 'common/schemas'
}
## VIASH END

def yaml_to_dict(file_path):
  with open(file_path, 'r') as stream:
    return yaml.safe_load(stream)

schema_file = Path(par["schema"]).absolute()

# Directories to look for the files referenced with `$ref` when they are not
# next to the schema. When run with Nextflow, only the schema itself is staged,
# so also look next to the file it links to, and in the copies of
# common/schemas/schema_*.yaml bundled with this component.
fallback_dirs = [schema_file.resolve().parent, Path(meta["resources_dir"])]

@functools.cache
def retrieve(uri):
  parsed = urlparse(uri)
  if parsed.scheme != "file":
    raise NoSuchResource(ref=uri)
  path = Path(unquote(parsed.path))

  if not path.exists():
    try:
      relative = path.relative_to(schema_file.parent)
    except ValueError:
      relative = Path(path.name)
    candidates = [dir / relative for dir in fallback_dirs]
    path = next((cand for cand in candidates if cand.exists()), None)
    if path is None:
      raise NoSuchResource(ref=uri)
    print(f"  Resolving '{relative}' to '{path}'", flush=True)

  return Resource.from_contents(yaml_to_dict(path), default_specification=DRAFT7)

print(">> Read input yaml", flush=True)
input_yaml = yaml_to_dict(par["input"])

print(">> Read schema", flush=True)
schema = yaml_to_dict(schema_file)
# resolve relative `$ref`s with respect to the location of the schema
schema.setdefault("$id", schema_file.as_uri())

print(">> Validate input yaml against schema", flush=True)
validator = jsonschema.Draft7Validator(schema, registry=Registry(retrieve=retrieve))
validator.validate(input_yaml)

print(">> Input yaml is valid", flush=True)
