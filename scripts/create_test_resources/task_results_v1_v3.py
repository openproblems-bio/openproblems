# /// script
# requires-python = ">=3.12"
# dependencies = ["lamindb==2.12.2", "pyyaml"]
# ///
"""Test resources: task results in the v1, v2 and v3 formats.

An archival copy: the files are copied as they are from the public S3 bucket, where they
were stored before the test resources moved to LaminDB. They were made by the scripts in
`scripts/create_resources/`, which are gone now; `SOURCES` says how. v2 and v3 were made by
running `process_task_results` on the raw results of a benchmark run: `raw/` holds its input,
`processed/` its output. They can't be made again, since that component has changed since. No
component is tested on them anymore, so they are not in `info.test_resources` of `_viash.yaml`.

Run from the root of the repository, which needs the AWS CLI and write access to the LaminDB
instance in `.lamin/current_instance`:

    uv run scripts/create_test_resources/task_results_v1_v3.py

Each version is stored as one folder artifact, whose uri is printed.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import lamindb as ln

sys.path.insert(0, "common/helper_functions")
import lamin_helpers as helpers  # noqa: E402

S3_DIR = "s3://openproblems-data/resources_test/openproblems"
# the scripts that made them, which were in scripts/create_resources/
SCRIPTS = "https://github.com/openproblems-bio/openproblems/blob/56e4278bb7b14845dc68668bbc19e1a57a672839/scripts/create_resources"
# how each version was made
SOURCES = {
  "v1": "copied from results/batch_integration_embed/data of openproblems-bio/website v2.3.6",
  "v2": (
    "processed with common/process_task_results/run of openproblems v2.0.0 from the raw results in"
    " s3://openproblems-data/resources/batch_integration/results/run_2024-06-28_13-20-27"
  ),
  "v3": (
    "processed with reporting/process_task_results of openproblems (October 2024) from the raw results in"
    " s3://openproblems-data/resources/task_batch_integration/results/run_2024-09-29_08-33-24"
  ),
}

helpers.track("scripts/create_test_resources/task_results_v1_v3.py")

for version in ["v1", "v2", "v3"]:
  name = f"task_results_{version}"
  output_dir = Path(tempfile.mkdtemp()) / name
  subprocess.run(
    ["aws", "s3", "sync", "--no-sign-request", "--only-show-errors", f"{S3_DIR}/{name}/", str(output_dir)],
    check=True,
  )
  artifact = helpers.save_artifact(
    output_dir,
    key=f"resources_test/{helpers.TASK}/{name}",
    description=(
      f"Task results in the {version} format, an archival copy of the S3 test resources,"
      f" {SOURCES[version]} by {SCRIPTS}/{name}.sh"
    ),
  )
  print(f"lamin://{helpers.INSTANCE}/artifact/{artifact.uid}")

ln.finish()
