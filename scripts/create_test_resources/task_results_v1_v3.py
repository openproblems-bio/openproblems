# /// script
# requires-python = ">=3.12"
# dependencies = ["lamindb==2.12.2", "pyyaml"]
# ///
"""Test resources: task results in the v1, v2 and v3 formats.

An archival copy: the files are copied as they are from the public S3 bucket, where they
were stored before the test resources moved to LaminDB. They can't be made again, since the
components that processed them have changed since. No component is tested on them anymore,
so they are not in `info.test_resources` of `_viash.yaml`.

Run from the root of the repository, which needs the AWS CLI and write access to the LaminDB
instance in `.lamin/current_instance`:

    uv run scripts/create_test_resources/task_results_v1_v3.py

Each version is stored as one collection, whose uri is printed.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import lamindb as ln

sys.path.insert(0, "common/helper_functions")
import lamin_helpers as helpers  # noqa: E402

S3_DIR = "s3://openproblems-data/resources_test/openproblems"

helpers.track("scripts/create_test_resources/task_results_v1_v3.py")

for version in ["v1", "v2", "v3"]:
  name = f"task_results_{version}"
  output_dir = Path(tempfile.mkdtemp()) / name
  subprocess.run(
    ["aws", "s3", "sync", "--no-sign-request", "--only-show-errors", f"{S3_DIR}/{name}/", str(output_dir)],
    check=True,
  )
  files = sorted(str(path.relative_to(output_dir)) for path in output_dir.rglob("*") if path.is_file())
  helpers.save_collection(
    output_dir,
    files,
    key=f"resources_test/{helpers.TASK}/{name}",
    description=f"Task results in the {version} format, an archival copy of the S3 test resources",
  )

ln.finish()
