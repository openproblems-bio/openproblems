#!/bin/bash

set -eo pipefail

## VIASH START
## VIASH END

function fail() {
  echo "$1"
  exit 1
}

cat > _viash.yaml << EOM
info:
  test_resources:
    - type: s3
      path: s3://openproblems-data/resources_test/common/pancreas
      dest: foo
EOM

echo ">> Run aws s3 sync"
"$meta_executable" \
  --input _viash.yaml \
  --output . \
  --quiet

echo ">> Check whether the right files were copied"
[ ! -f foo/dataset.h5ad ] && fail "foo/dataset.h5ad should have been copied"

echo ">> Infer the type from the path"
cat > infer.yaml << EOM
info:
  test_resources:
    - path: s3://openproblems-data/resources_test/common/pancreas
      dest: bar
EOM

"$meta_executable" \
  --input infer.yaml \
  --output . \
  --dryrun | tee infer.log

grep -q "(dryrun) download: s3://openproblems-data/resources_test/common/pancreas/dataset.h5ad" infer.log || \
  fail "The s3 resource should have been synced"
[ -f bar/dataset.h5ad ] && fail "A dry run should not copy files"

echo ">> Fail on an unsupported type, before syncing anything"
cat > unsupported.yaml << EOM
info:
  test_resources:
    - path: s3://openproblems-data/resources_test/common/pancreas
      dest: baz
    - path: gs://openproblems-data/resources_test/common/pancreas
      dest: qux
EOM

if "$meta_executable" --input unsupported.yaml --output . --quiet > unsupported.log 2>&1; then
  cat unsupported.log
  fail "An unsupported type should result in an error"
fi
cat unsupported.log
grep -q "unsupported type 'gs'" unsupported.log || fail "The error should mention the unsupported type"
[ -f baz/dataset.h5ad ] && fail "Nothing should be synced when a type is unsupported"

echo ">> Fail when a sync fails, even if a later one succeeds"
cat > failing.yaml << EOM
info:
  test_resources:
    - path: s3://openproblems-this-bucket-does-not-exist/resources_test
      dest: failing
    - path: s3://openproblems-data/resources_test/common/pancreas
      dest: succeeding
EOM

if "$meta_executable" --input failing.yaml --output . --dryrun > failing.log 2>&1; then
  cat failing.log
  fail "A failing sync should result in an error"
fi
cat failing.log

echo ">> Sync a LaminDB resource"
cat > lamin.yaml << EOM
info:
  test_resources:
    - path: lamin://openproblems-bio/openproblems/artifact/iANCWlytPOdNqPTv0000
      dest: resources_test/task_results_v4
EOM

"$meta_executable" \
  --input lamin.yaml \
  --output lamin_out \
  --dryrun | tee lamin_dryrun.log

grep -q "(dryrun) sync: lamin://openproblems-bio/openproblems/artifact/iANCWlytPOdNqPTv0000 (iANCWlytPOdNqPTv0000) to resources_test/task_results_v4" lamin_dryrun.log || \
  fail "The dry run should list the LaminDB resource"
[ -e lamin_out/resources_test/task_results_v4 ] && fail "A dry run should not copy files"

"$meta_executable" \
  --input lamin.yaml \
  --output lamin_out

[ ! -f lamin_out/resources_test/task_results_v4/raw/task_info.yaml ] && \
  fail "lamin_out/resources_test/task_results_v4/raw/task_info.yaml should have been copied"

echo ">> Test succeeded!"
