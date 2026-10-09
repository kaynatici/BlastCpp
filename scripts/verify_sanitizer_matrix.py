#!/usr/bin/env python3
import subprocess
from pathlib import Path

builds = [
    ("Normal", "build", ["./blastcpp_tests"]),
    ("ASan+UBSan", "build-asan", ["./blastcpp_tests"]),
    ("TSan", "build-tsan", ["setarch", "x86_64", "-R", "./blastcpp_tests"])
]

results = {}
root = Path(__file__).resolve().parent.parent

for name, bdir, cmd in builds:
    results[name] = []
    print(f"=== Running {name} (3 runs) ===")
    for r in range(1, 4):
        p = subprocess.run(cmd, cwd=root / bdir, capture_output=True, text=True)
        out = p.stdout.strip()
        last_line = [l for l in out.splitlines() if "assertions in" in l]
        summary = last_line[0] if last_line else f"FAILED (code {p.returncode})"
        print(f"  Run {r}: {summary}")
        results[name].append((p.returncode, summary))

print("\n=== SUMMARY OF ASSERTION COUNTS ===")
all_same = True
first_summary = results["Normal"][0][1]
for name, runs in results.items():
    for r_idx, (code, summary) in enumerate(runs, 1):
        print(f"{name:12s} Run {r_idx}: ReturnCode={code} | {summary}")
        if summary != first_summary or code != 0:
            all_same = False

print(f"\nAll runs identical: {all_same}")
assert all_same, "Assertion counts must be identical across normal, ASan+UBSan and TSan builds (3 runs each)!"
