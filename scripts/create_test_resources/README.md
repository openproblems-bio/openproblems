# Test resources

Each script in this directory creates one set of test resources and stores it in the public LaminDB instance [`openproblems-bio/openproblems`](https://lamin.ai/openproblems-bio/openproblems), as one folder artifact.

| Script | Artifact | Used by |
| --- | --- | --- |
| `task_results_v1.py` | `resources_test/openproblems/task_results_v1` | nothing, an archival copy of the old S3 test resources |
| `task_results_v2.py` | `resources_test/openproblems/task_results_v2` | nothing, an archival copy of the old S3 test resources |
| `task_results_v3.py` | `resources_test/openproblems/task_results_v3` | nothing, an archival copy of the old S3 test resources |
| `task_results_v4.py` | `resources_test/openproblems/task_results_v4` | the `reporting` components |
| `task_results_v5.py` | `resources_test/openproblems/task_results_v5` | `get_results` with `--input_runs` |

## Running a script

`task_results_v4.py` and `task_results_v5.py` use Nextflow 25.10.5, which [requires Java 17 through 25](https://github.com/nextflow-io/nextflow/blob/v25.10.5/docs/install.md#requirements). Nextflow runs on the host even though Docker runs the workflow tasks. Before generating resources, check that the pinned release starts:

```bash
NXF_VER=25.10.5 nextflow -version
```

If you have multiple Java versions installed, set `NXF_JAVA_HOME` to the directory of a compatible JDK.

You need write access to `openproblems-bio/openproblems`. The `.lamin` directory in the root of this repository connects to that instance, so run the scripts from there. Each script lists its dependencies, so `uv` installs them:

```bash
AWS_PROFILE=op uv run scripts/create_test_resources/task_results_v4.py
```

The docstring of each script says what else it needs, e.g. the components built with `viash ns build --setup cachedbuild`.

This tracks the run in LaminDB with the project `openproblems-bio/openproblems` and links it to the script on GitHub if the script is committed and pushed. If the outputs change, the artifact gets a new version; update its uid in `info.test_resources` of `_viash.yaml`.

To download the test resources in `_viash.yaml`, run `scripts/sync_resources.sh`.
