#!/bin/bash

set -eo pipefail

## VIASH START
par_input='_viash.yaml'
par_output='.'
## VIASH END

# lamin_sync.py of edaro/viash-actions v7, pinned to a commit (as in scripts/sync_resources.sh).
# The docker image contains a copy with its dependencies installed, see config.vsh.yaml.
LAMIN_SYNC="${LAMIN_SYNC:-https://raw.githubusercontent.com/edaro/viash-actions/7e0921e6361c0dcdf10d6c6e810b4fa6a095a88a/project/sync-and-cache/lamin_sync.py}"

extra_params=( )

if [ "$par_quiet" == "true" ]; then
  extra_params+=( "--quiet" )
fi
if [ "$par_dryrun" == "true" ]; then
  extra_params+=( "--dryrun" )
fi
if [ "$par_delete" == "true" ]; then
  extra_params+=( "--delete" )
fi

if [ ! -z ${par_exclude+x} ]; then
  IFS=";"
  for var in $par_exclude; do
    unset IFS
    extra_params+=( "--exclude" "$var" )
  done
fi

function sync_s3() {
  local s3_path="$1"
  local dest_path="$2"
  AWS_EC2_METADATA_DISABLED=true \
    aws s3 sync \
    "$s3_path" \
    "$dest_path" \
    --no-sign-request \
    "${extra_params[@]}"
}

work_dir=$(mktemp -d)
trap 'rm -rf "$work_dir"' EXIT
resources_json="$work_dir/test_resources.json"

# list the test resources, inferring a missing type from the scheme of the path
yq -o=json \
  '(.info.test_resources // []) | map(.type = (.type // (.path | sub("://.*", ""))))' \
  "$par_input" > "$resources_json"

function get_field() {
  yq -p=json -o=yaml ".[$1].$2" "$resources_json"
}

n_resources=$(yq -p=json -o=yaml 'length' "$resources_json")

# check the types before syncing anything
has_lamin=false
for (( i=0; i<n_resources; i++ )); do
  type=$(get_field "$i" type)
  case "$type" in
    s3) ;;
    lamin) has_lamin=true ;;
    *)
      echo "Error: test resource '$(get_field "$i" path)' has unsupported type '$type'." >&2
      echo "Use an 's3://' or 'lamin://' path, or set the type to 's3' or 'lamin'." >&2
      exit 1
      ;;
  esac
done

mkdir -p "$par_output"

for (( i=0; i<n_resources; i++ )); do
  type=$(get_field "$i" type)
  if [ "$type" == "s3" ]; then
    path=$(get_field "$i" path)
    dest=$(get_field "$i" dest)
    echo "Syncing '$path' to '$dest'..."
    sync_s3 "$path" "$par_output/$dest"
  fi
done

if [ "$has_lamin" == "true" ]; then
  # lamin_sync.py resolves the dests relative to the working directory
  cd "$par_output"

  uv run --script "$LAMIN_SYNC" resolve \
    --resources "$resources_json" \
    --manifest "$work_dir/manifest.json"

  if [ "$par_dryrun" == "true" ]; then
    yq -p=json -o=yaml \
      '.resources[] | .path as $path | .items[] | "(dryrun) sync: " + $path + " (" + .uid + ") to " + .target' \
      "$work_dir/manifest.json"
  else
    uv run --script "$LAMIN_SYNC" sync \
      --manifest "$work_dir/manifest.json"
  fi
fi
