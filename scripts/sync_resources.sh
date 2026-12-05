#!/bin/bash

set -e

# download the test resources in `_viash.yaml` from LaminDB, like CI does
# (lamin_sync.py of edaro/viash-actions v7, pinned to a commit)
LAMIN_SYNC=https://raw.githubusercontent.com/edaro/viash-actions/7e0921e6361c0dcdf10d6c6e810b4fa6a095a88a/project/sync-and-cache/lamin_sync.py
WORK_DIR=$(mktemp -d)
trap 'rm -rf "$WORK_DIR"' EXIT

yq -o=json '.info.test_resources | map(.type = .type // (.path | sub("://.*", "")))' _viash.yaml \
  > "$WORK_DIR/test_resources.json"

uv run --script "$LAMIN_SYNC" resolve \
  --resources "$WORK_DIR/test_resources.json" \
  --manifest "$WORK_DIR/manifest.json"
uv run --script "$LAMIN_SYNC" sync \
  --manifest "$WORK_DIR/manifest.json"
