import json
import sys

# Usage: python combine_corrections.py out.json corr1.json corr2.json corr3.json

out_file = sys.argv[1]
input_files = sys.argv[2:]

combined = {
    "schema_version": 2,
    "corrections": []
}

for fpath in input_files:
    with open(fpath) as f:
        data = json.load(f)
        if "corrections" in data:
            combined["corrections"].extend(data["corrections"])
        else:
            # In case the converter writes only one correction block directly
            combined["corrections"].append(data)

with open(out_file, "w") as out:
    json.dump(combined, out, indent=2)

print(f"✅ Combined {len(input_files)} files into {out_file}")
