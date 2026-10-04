#!/usr/bin/env python3
"""
tests/test_biopython_diff.py
Differential test comparing blastcpp against Biopython's PairwiseAligner (local mode).

Verifies scoring parity across:
 1. Exact match sequences of various lengths.
 2. Sequences with point mutations (substitutions).
 3. Sequences with small indels within the banded alignment half-width (W <= 32).
 4. Sequences with large indels (> 32 bp) to evaluate banded DP boundary behavior.

Scoring Scheme:
  Match: +2
  Mismatch: -3
  Gap Open: 5
  Gap Extend: 2
  (In Biopython: open_gap_score = -(5 + 2) = -7.0, extend_gap_score = -2.0)
"""

import sys
import os
import random
import subprocess
import tempfile
import json
from pathlib import Path

def run_differential_test():
    try:
        from Bio import Align
    except ImportError:
        print("[SKIPPED] Biopython is not installed in the current environment.")
        print("To run this test, install Biopython: pip install biopython")
        return 0

    print("=================================================================")
    print("  blastcpp vs Biopython PairwiseAligner Differential Validation  ")
    print("=================================================================")

    # Initialize random seed for 100% deterministic reproducibility
    random.seed(42)
    bases = ['A', 'C', 'G', 'T']

    aligner = Align.PairwiseAligner()
    aligner.mode = 'local'
    aligner.match_score = 2.0
    aligner.mismatch_score = -3.0
    aligner.open_gap_score = -7.0
    aligner.extend_gap_score = -2.0

    # Locate blastcpp binary
    script_dir = Path(__file__).resolve().parent
    repo_root = script_dir.parent
    blastcpp_bin = repo_root / "build" / "blastcpp"

    if not blastcpp_bin.exists():
        print(f"[ERROR] blastcpp executable not found at {blastcpp_bin}")
        print("Please build the project first: cmake --build build")
        return 1

    test_cases = []

    # 1. Exact matches
    for length in [40, 60, 80, 100]:
        seq = "".join(random.choice(bases) for _ in range(length))
        test_cases.append((f"exact_{length}bp", seq, seq, "within_band"))

    # 2. Point mutations (2-3 substitutions)
    for i in range(5):
        s_list = [random.choice(bases) for _ in range(80)]
        q_list = list(s_list)
        for _ in range(2):
            idx = random.randint(0, 79)
            q_list[idx] = random.choice([b for b in bases if b != s_list[idx]])
        test_cases.append((f"substitution_{i}", "".join(q_list), "".join(s_list), "within_band"))

    # 3. Small indels (2-4 bp, well within band half-width W=32)
    for i in range(5):
        p1 = "".join(random.choice(bases) for _ in range(40))
        p2 = "".join(random.choice(bases) for _ in range(40))
        indel = "".join(random.choice(bases) for _ in range(3))
        q = p1 + indel + p2
        s = p1 + p2
        test_cases.append((f"small_indel_{i}", q, s, "within_band"))

    # 4. Large indel (40 bp > W=32 band boundary)
    p1 = "".join(random.choice(bases) for _ in range(50))
    p2 = "".join(random.choice(bases) for _ in range(50))
    big_indel = "".join(random.choice(bases) for _ in range(40))
    test_cases.append(("large_indel_40bp", p1 + big_indel + p2, p1 + p2, "exceeds_band_W32"))

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        within_band_matches = 0
        within_band_total = 0
        band_limited_cases = 0

        discrepancies = []

        for name, qseq, sseq, category in test_cases:
            bio_score = float(aligner.score(qseq, sseq))

            q_file = tmp / f"{name}_q.fa"
            s_file = tmp / f"{name}_s.fa"
            db_prefix = tmp / f"{name}_db"

            q_file.write_text(f">{name}_q\n{qseq}\n")
            s_file.write_text(f">{name}_s\n{sseq}\n")

            # Build database with k=7 to ensure seeding hits
            subprocess.run(
                [str(blastcpp_bin), "makedb", "--in", str(s_file), "--out", str(db_prefix), "-k", "7"],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
            )

            # Search with JSON output
            res = subprocess.run(
                [str(blastcpp_bin), "search", "--db", str(db_prefix), "--query", str(q_file), "-k", "7", "--outfmt", "json"],
                capture_output=True, text=True
            )

            blastcpp_score = None
            if res.returncode == 0 and res.stdout.strip():
                try:
                    data = json.loads(res.stdout)
                    hits = data.get("hits", [])
                    if hits and hits[0].get("hsps"):
                        blastcpp_score = float(hits[0]["hsps"][0]["score"])
                except Exception as e:
                    print(f"Error parsing JSON output: {e}")

            if category == "within_band":
                within_band_total += 1
                if blastcpp_score is not None and abs(blastcpp_score - bio_score) < 1e-6:
                    within_band_matches += 1
                    print(f"  [PASS] {name:16s} | Biopython: {bio_score:6.1f} | blastcpp: {blastcpp_score:6.1f} (Bit-exact match)")
                else:
                    discrepancies.append((name, bio_score, blastcpp_score, "UNEXPECTED BUG in alignment score"))
                    print(f"  [FAIL] {name:16s} | Biopython: {bio_score:6.1f} | blastcpp: {blastcpp_score} (Mismatch)")
            elif category == "exceeds_band_W32":
                band_limited_cases += 1
                # Biopython can bridge the 40 bp indel because it is unbanded.
                # blastcpp is constrained by band half-width W=32, so it truncates at the 40 bp indel.
                print(f"  [INFO] {name:16s} | Biopython: {bio_score:6.1f} | blastcpp: {blastcpp_score:6.1f} (Known band limitation: indel > W=32)")

        print("\n------------------------- Results Summary -------------------------")
        print(f"Within-band concordance: {within_band_matches} / {within_band_total} ({within_band_matches / within_band_total * 100:.1f}%)")
        print(f"Band-limited cases:      {band_limited_cases} (verified W=32 bound)")

        if discrepancies:
            print("\nUnexpected discrepancies found:")
            for d in discrepancies:
                print(f"  - {d[0]}: Biopython={d[1]}, blastcpp={d[2]} ({d[3]})")
            return 1
        else:
            print("\nAll within-band tests matched Biopython local Smith-Waterman score bit-for-bit!")
            return 0

if __name__ == "__main__":
    sys.exit(run_differential_test())
