import pandas as pd
import yaml
import json

## VIASH START
par = {
  'input': 'work/d4/f4fabc8aa4f2308841d4ab57bcff62/_viash_par/input_1/dataset.h5ad',
  'schema': 'work/d4/f4fabc8aa4f2308841d4ab57bcff62/_viash_par/schema_1/schema.yaml',
  'stop_on_error': False,
  'output': 'work/d4/f4fabc8aa4f2308841d4ab57bcff62/out.yaml',
}
## VIASH END

# TODO: need to refactor to reuse the same helper functions as in 'run_and_check_output.py'.

def read_anndata_struct(path, is_zarr):
    """The names of what each slot of an AnnData file holds, with X as the slot 'X' itself.

    Only the structure of the file is read, not its data: checking which slots a dataset has
    should not need the memory to load it.
    """
    if is_zarr:
        import zarr
        root = zarr.open_group(path, mode="r")
    else:
        import h5py
        root = h5py.File(path, "r")

    struct = {}
    for slot in root.keys():
        if slot == "X":
            struct["X"] = ["X"]
            continue
        elem = root[slot]
        if not hasattr(elem, "keys"):
            continue
        names = set(elem.keys())
        if slot in ["obs", "var"]:
            # the index of a data frame is not one of its columns
            names -= {elem.attrs.get("_index"), "__categories"}
        struct[slot] = sorted(names)
    return struct

def check_h5ad_struct(struc, struc_fields, names):
    missing = []
    if struc == "X":
        struc_fields["name"] = "X"
        struc_fields = [struc_fields]
    for obj in struc_fields:
        if obj.get('required') and obj['name'] not in names:
            missing.append(obj['name'])
        # todo: check types
    return missing

def check_df_columns(df, columns):
    missing = []
    for col in columns:
        if col not in df.columns:
            missing.append(col)
    return missing

print("Load schema", flush=True)
with open(par["schema"], "r") as f:
    schema = yaml.safe_load(f)

schema_info = schema.get("info")
assert schema_info, "Schema must contain an 'info' field"

schema_info_format = schema_info.get("format")
assert schema_info_format, "Schema must contain a '.info.format' field"

format_type = schema_info_format.get("type")
anndata_types = ["h5ad", "anndata_hdf5", "anndata_zarr"]
assert format_type in anndata_types, f".info.format.type must be one of {anndata_types}"

# create output data structure
out = {
    "exit_code": 0,
    "error": {},
    "data_schema": "ok"
}

print('Load data', flush=True)
if format_type in anndata_types:
    data = read_anndata_struct(par['input'], is_zarr=format_type == "anndata_zarr")
elif format_type == "csv":
    data = pd.read_csv(par['input'])
elif format_type == "tsv":
    data = pd.read_csv(par['input'], sep="\t")
elif format_type == "parquet":
    data = pd.read_parquet(par['input'])
else:
    raise ValueError(f"Unknown .info.format.type '{format_type}'")

out = {
    "exit_code": 0,
    "error": {},
    "data_schema": "ok"
}
print("Check file against schema", flush=True)
if format_type in anndata_types:
    for struc, struc_fields in schema_info_format.items():
        if struc == "type":
            continue
        print("Checking slot", struc, flush=True)
        missing = check_h5ad_struct(struc, struc_fields, data.get(struc, []))
        if missing:
            print(f"Dataset is missing {struc} {missing}", flush=True)
            out['exit_code'] = 1
            out['data_schema'] = 'not ok'
            out['error'][struc] = missing
elif format_type in ["csv", "tsv", "parquet"]:
    columns = schema_info_format.get("columns") or []
    missing = check_df_columns(data, columns)

with open(par["output"], "w") as f:
    json.dump(out, f, indent=2)

if par['stop_on_error']:
    exit(out['exit_code'])  
