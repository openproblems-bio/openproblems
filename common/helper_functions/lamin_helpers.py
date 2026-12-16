"""Shared steps of the scripts that store the data of a task in LaminDB.

Meant for the uv scripts in `scripts/` of a task repository, run from its root:

    sys.path.insert(0, "common/helper_functions")
    import lamin_helpers

The task is read from `_viash.yaml`, the instance from the `.lamin` directory in the root
of the repository.
"""

import subprocess
from pathlib import Path

import lamindb as ln
import yaml


def git(*args):
  return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout.strip()


REPO_ROOT = Path(git("rev-parse", "--show-toplevel"))
PROJECT_CONFIG = yaml.safe_load((REPO_ROOT / "_viash.yaml").read_text())
TASK = PROJECT_CONFIG["name"]
PROJECT = f"{PROJECT_CONFIG['organization']}/{TASK}"
REPO_URL = PROJECT_CONFIG["links"]["repository"]
INSTANCE = (REPO_ROOT / ".lamin" / "current_instance").read_text().strip()


def check_instance():
  """Make sure lamindb connected to the instance in the .lamin directory, e.g. not to one set in the environment."""
  instance = ln.setup.settings.instance.slug
  if instance != INSTANCE:
    raise RuntimeError(f"Connected to '{instance}' instead of '{INSTANCE}'")


def track(script):
  """Track a run of `script`, given as its path from the root of the repository.

  The run is labelled with the project of the task, which is created if needed.
  """
  check_instance()
  project = get_project()
  # every task has its scripts at the same paths, so the task is part of the key
  # called from here, ln.track() would take this module as the source code of the script
  ln.track(key=f"{TASK}/{script}", project=project, path=REPO_ROOT / script)
  link_to_github(script)


def link_to_github(script):
  """Point the transform of the current run to the script on GitHub.

  Only done when the script is committed and pushed, so the link shows the code that ran.
  """
  commit = git("rev-parse", "HEAD")
  if git("status", "--porcelain", "--", str(REPO_ROOT / script)) or not git("branch", "-r", "--contains", commit):
    print(f"Not linking to GitHub: {script} has uncommitted or unpushed changes")
    return
  transform = ln.context.transform
  transform.reference = f"{REPO_URL}/blob/{commit}/{script}"
  transform.reference_type = "url"
  transform.save()


def get_project():
  """Get the project of the task, create it if needed."""
  project = ln.Project.filter(name=PROJECT).one_or_none()
  if project is None:
    project = ln.Project(name=PROJECT, url=REPO_URL).save()
  return project


def component_source(target_dir):
  """Describe what a built component runs: its arguments, engines and resource files.

  This text is the source code of the transform of a component, so the component gets a new
  version in LaminDB exactly when the text changes. Labels, descriptions and the commit the
  component was built from are left out, so that they do not make it look changed.
  """
  target_dir = Path(target_dir)
  config = yaml.safe_load((target_dir / ".config.vsh.yaml").read_text())
  source_dir = REPO_ROOT / Path(config["build_info"]["config"]).parent
  arguments = [
    {key: arg[key] for key in ["name", "type", "direction", "required", "multiple", "default"] if key in arg}
    for group in config.get("argument_groups", [])
    for arg in group["arguments"]
  ]
  spec = {
    "task": TASK,
    "namespace": config["namespace"],
    "name": config["name"],
    "arguments": arguments,
    "engines": config.get("engines", []),
  }
  parts = [yaml.safe_dump(spec, sort_keys=False)]
  for resource in config.get("resources", []):
    # resources are copied next to the built component, except for its script
    file = target_dir / resource["path"]
    if not file.exists():
      file = source_dir / resource["path"]
    parts.append(f"# --- {resource['path']}\n{file.read_text()}")
  return "\n".join(parts)


def register_components(target_dirs):
  """Get or create the transform of each built component.

  Returns the uid of each transform by `<namespace>/<name>`. A component that was registered
  before gets the uid it had then, so a uid that differs from an earlier run means the
  component changed.
  """
  from lamindb_setup.core.hashing import hash_string

  check_instance()
  project = get_project()
  uids = {}
  for target_dir in target_dirs:
    config = yaml.safe_load((Path(target_dir) / ".config.vsh.yaml").read_text())
    name = f"{config['namespace']}/{config['name']}"
    key = f"{TASK}/{name}"
    source = component_source(target_dir)
    transform = ln.Transform.filter(key=key, hash=hash_string(source)).first()
    if transform is None:
      transform = ln.Transform(key=key, source_code=source, kind="script", description=config.get("label")).save()
      transform.projects.add(project)
    uids[name] = transform.uid
  return uids


def save_artifact(path, key, description):
  """Store `path` as an artifact under `key`, or get the one with the same key and content.

  lamindb returns an artifact with the same content even if it has another key, which would
  put a file under the wrong key in a collection. In that case a new artifact is made.
  """
  artifact = ln.Artifact(path, key=key, description=description, overwrite_versions=False)
  if artifact.key != key:
    artifact = ln.Artifact.filter(key=key, hash=artifact.hash).first() or ln.Artifact(
      path, key=key, description=description, overwrite_versions=False, skip_hash_lookup=True
    )
  return artifact.save()


def save_collection(output_dir, files, key, description):
  """Store each file as an artifact under `key` and group them in a collection with that key.

  Earlier versions keep their files, so a pinned version of the collection stays downloadable.
  """
  artifacts = [
    save_artifact(Path(output_dir) / file, key=f"{key}/{file}", description=f"{description}: {file}")
    for file in files
  ]
  # lamindb would return a collection with the same content under another key, and give it
  # this key, so look for one with this key and these artifacts instead
  ids = {artifact.id for artifact in artifacts}
  collection = next(
    (c for c in ln.Collection.filter(key=key) if set(c.artifacts.values_list("id", flat=True)) == ids),
    None,
  )
  if collection is None:
    collection = ln.Collection(artifacts, key=key, description=description, skip_hash_lookup=True).save()
  print(f"lamin://{INSTANCE}/collection/{collection.uid}")
  return collection
