import datetime
import yaml
import json

## VIASH START
par = {
    "input": ".",
    "task_id": "denoising",
    "output": "output/task.json",
}
## VIASH END

def json_default(obj):
    # YAML parses unquoted values such as `2024-05-01` as dates
    if isinstance(obj, (datetime.date, datetime.datetime)):
        return obj.isoformat()
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")

with open(par["input"], "r") as f:
    yaml_file = yaml.safe_load(f)

# serialise before opening the output file, so a failure doesn't leave a half-written file
json_str = json.dumps(yaml_file, indent=2, default=json_default)

with open(par["output"], "w") as out:
    out.write(json_str)
