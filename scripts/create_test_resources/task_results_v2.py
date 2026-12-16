# /// script
# requires-python = ">=3.12"
# dependencies = ["lamindb==2.12.2", "pyyaml"]
# ///
"""Test resources: task results in the v2 format.

An archival copy of the test resources that were on S3 before they moved to LaminDB, copied as
they are. They were made by `scripts/create_resources/task_results_v2.sh`, which is gone now
(see `SCRIPT`), by running `common/process_task_results/run` of openproblems v2.0.0 on the raw
results of a run of the batch integration benchmark, in `SOURCE`. `raw/` holds its input,
`processed/` its output.

They can't be made again, since the components that made them have changed since. No component
is tested on them anymore, so they are not in `info.test_resources` of `_viash.yaml`.

Run from the root of the repository, which needs the AWS CLI and write access to the LaminDB
instance in `.lamin/current_instance`:

    uv run scripts/create_test_resources/task_results_v2.py

The files are stored as one folder artifact, whose uri is printed at the end.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import lamindb as ln

sys.path.insert(0, "common/helper_functions")
import lamin_helpers as helpers  # noqa: E402

# the script that made them
SCRIPT = "https://github.com/openproblems-bio/openproblems/blob/56e4278bb7b14845dc68668bbc19e1a57a672839/scripts/create_resources/task_results_v2.sh"
# the raw results they were made from
SOURCE = "s3://openproblems-data/resources/batch_integration/results/run_2024-06-28_13-20-27"

helpers.track("scripts/create_test_resources/task_results_v2.py")

# copy the test resources from S3
output_dir = Path(tempfile.mkdtemp()) / "task_results_v2"
subprocess.run(
  [
    "aws", "s3", "sync", "--no-sign-request", "--only-show-errors",
    "s3://openproblems-data/resources_test/openproblems/task_results_v2/", output_dir,
  ],
  check=True,
)

artifact = helpers.save_artifact(
  output_dir,
  key=f"resources_test/{helpers.TASK}/task_results_v2",
  description=(
    "Task results in the v2 format, an archival copy of the S3 test resources,"
    f" processed with common/process_task_results/run of openproblems v2.0.0 from the raw results in {SOURCE} by {SCRIPT}"
  ),
)
print(f"lamin://{helpers.INSTANCE}/artifact/{artifact.uid}")

ln.finish()
