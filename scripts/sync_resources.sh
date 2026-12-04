#!/bin/bash

set -e

# download the test resources in `_viash.yaml` from LaminDB, like CI does
# (lamin_sync.py of edaro/viash-actions v7, pinned to a commit)
LAMIN_SYNC=https://raw.githubusercontent.com/edaro/viash-actions/7e0921e6361c0dcdf10d6c6e810b4fa6a095a88a/project/sync-and-cache/lamin_sync.py
MANIFEST=$(mktemp)
trap 'rm -f "$MANIFEST"' EXIT

uv run --script "$LAMIN_SYNC" resolve "$MANIFEST"
uv run --script "$LAMIN_SYNC" sync "$MANIFEST"
