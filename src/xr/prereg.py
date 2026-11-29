"""Append a row to results/s13/prereg13.jsonl (same format as XR0-Y0). Usage: python -m src.xr.prereg <json-file>"""
import json, sys, time
from src.xr.xr_common import ROOT
row = json.load(open(sys.argv[1], encoding="utf-8"))
row["t"] = time.strftime("%Y-%m-%d %H:%M:%S")
with open(ROOT / "results" / "s13" / "prereg13.jsonl", "a", encoding="utf-8") as f:
    f.write(json.dumps(row) + "\n")
print("appended", row["id"], row["t"])
