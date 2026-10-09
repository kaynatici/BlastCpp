#!/usr/bin/env python3
"""
scripts/verify_sanitizer_matrix.py
Runs 3 runs each across Normal, ASan+UBSan, and TSan builds.
Verifies identical assertion counts and 100% clean sanitizer status.
"""

import sys
import time
import subprocess
from pathlib import Path

root = Path("/root/projects/blastcpp")

builds = [
    ("Normal", ["./build/blastcpp_tests"]),
    ("ASan+UBSan", ["./build-asan/blastcpp_tests"]),
    ("TSan", ["/usr/bin/setarch", "x86_64", "-R", "./build-tsan/blastcpp_tests"])
]

results = {}

for name, cmd in builds:
    results[name] = []
    print(f"=== Running {name} (3 runs) ===", flush=True)
    for r in range(1, 4):
        p = subprocess.run(cmd, cwd=root, capture_output=True, text=True)
        out = p.stdout.strip()
        last_line = [l for l in out.splitlines() if "assertions in" in l]
        summary = last_line[0] if last_line else f"FAILED (code {p.returncode})"
        if p.returncode != 0:
            print(f"  Run {r} FAILED (code {p.returncode}):\nSTDOUT: {p.stdout}\nSTDERR: {p.stderr}", flush=True)
        else:
            print(f"  Run {r}: {summary}", flush=True)
        results[name].append((p.returncode, summary))
        time.sleep(1)

print("\n=== SUMMARY OF ASSERTION COUNTS ===", flush=True)
all_same = True
first_summary = results["Normal"][0][1]
for name, runs in results.items():
    for r_idx, (code, summary) in enumerate(runs, 1):
        print(f"{name:12s} Run {r_idx}: ReturnCode={code} | {summary}", flush=True)
        if summary != first_summary or code != 0:
            all_same = False

print(f"\nAll runs identical: {all_same}", flush=True)
if not all_same:
    sys.exit(1)

print("ALL SANITIZER MATRIX RUNS VERIFIED SUCCESSFULLY!", flush=True)
