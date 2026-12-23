import json
from pathlib import Path

with open("data/sensitivity_truth.json") as f:
    truth = json.load(f)

for qlen in [300, 1000]:
    cell_truth = [t for t in truth if t["target_length"] == qlen and abs(t["target_identity"] - 0.80) < 1e-4]
    print(f"Cell {qlen}bp / 80%: {len(cell_truth)} queries")
    for t in cell_truth[:5]:
        print("  ", t["query_id"], t["strand"], t["sstart"], t["send"])
