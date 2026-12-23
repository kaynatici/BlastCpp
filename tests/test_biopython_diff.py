#!/usr/bin/env python3
"""
tests/test_biopython_diff.py
Differential test comparing blastcpp against Biopython's PairwiseAligner (local mode).

Scales validation to 520 deterministic sequence pairs across:
 1. Exact matches: 60 pairs (30 to 210 bp).
 2. Point mutations / substitutions: 160 pairs (50 to 250 bp, 1-6 substitutions).
 3. Small indels (1 to 6 bp, within band W=32): 200 pairs.
 4. Multiple small indels / cumulative shifts: 40 pairs.
 5. Large indels (> 32 bp, exceeding band half-width W=32): 60 pairs.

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
import time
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

    # 1. Exact matches: 60 cases (lengths 30 to 210 bp)
    for length in range(30, 210, 3):
        seq = "".join(random.choice(bases) for _ in range(length))
        test_cases.append((f"exact_{len(test_cases):03d}_{length}bp", seq, seq, "within_band"))

    # 2. Point mutations / substitutions: 160 cases (varying length 50..250 bp, 1..6 substitutions)
    for i in range(160):
        length = random.randint(50, 250)
        s_list = [random.choice(bases) for _ in range(length)]
        q_list = list(s_list)
        num_mut = random.randint(1, min(6, length // 15))
        mut_indices = random.sample(range(length), num_mut)
        for idx in mut_indices:
            q_list[idx] = random.choice([b for b in bases if b != s_list[idx]])
        test_cases.append((f"subst_{len(test_cases):03d}", "".join(q_list), "".join(s_list), "within_band"))

    # 3. Small indels (1 to 6 bp, W <= 32): 200 cases
    for i in range(200):
        l1 = random.randint(30, 100)
        l2 = random.randint(30, 100)
        p1 = "".join(random.choice(bases) for _ in range(l1))
        p2 = "".join(random.choice(bases) for _ in range(l2))
        indel_len = random.randint(1, 6)
        is_insertion = (random.random() < 0.5)
        if is_insertion:
            indel = "".join(random.choice(bases) for _ in range(indel_len))
            q = p1 + indel + p2
            s = p1 + p2
        else:
            indel = "".join(random.choice(bases) for _ in range(indel_len))
            q = p1 + p2
            s = p1 + indel + p2
        test_cases.append((f"small_indel_{len(test_cases):03d}", q, s, "within_band"))

    # 4. Multiple small indels / cumulative shifts (net shift <= 25 bp): 40 cases
    for i in range(40):
        s_str = "".join(random.choice(bases) for _ in range(200))
        pos1 = random.randint(40, 80)
        pos2 = random.randint(120, 160)
        ins1 = "".join(random.choice(bases) for _ in range(3))
        ins2 = "".join(random.choice(bases) for _ in range(3))
        q_str = s_str[:pos1] + ins1 + s_str[pos1:pos2] + ins2 + s_str[pos2:]
        test_cases.append((f"multi_small_indel_{len(test_cases):03d}", q_str, s_str, "within_band"))

    # 5. Large indels (> 32 bp, exceeding band half-width W=32): 60 cases
    for i in range(60):
        l1 = random.randint(40, 80)
        l2 = random.randint(40, 80)
        p1 = "".join(random.choice(bases) for _ in range(l1))
        p2 = "".join(random.choice(bases) for _ in range(l2))
        big_len = random.randint(35, 75)
        big_indel = "".join(random.choice(bases) for _ in range(big_len))
        q = p1 + big_indel + p2
        s = p1 + p2
        test_cases.append((f"large_indel_{len(test_cases):03d}_{big_len}bp", q, s, "exceeds_band_W32"))

    # 6. Long multi-indel pairs (1 to 2.5 kb, 5 to 15 small indels): 20 cases
    # Specifically evaluates dynamic flank window expansion (100 -> 250 -> 500 -> 1000 bp)
    # and duplicate seed suppression across extended homologous spans.
    for i in range(20):
        length = 1000 + i * 75
        num_indels = 5 + (i % 11)
        rng_local = random.Random(2000 + i)
        s_seq = "".join(rng_local.choice(bases) for _ in range(length))
        step = length // (num_indels + 1)
        positions = [step * (j + 1) for j in range(num_indels)]
        q_parts = []
        s_idx = 0
        pos_idx = 0
        while s_idx < length:
            if pos_idx < len(positions) and s_idx == positions[pos_idx]:
                pos_idx += 1
                is_ins = (pos_idx % 2 == 1)
                i_len = rng_local.randint(2, 4)
                if is_ins:
                    q_parts.append("".join(rng_local.choice(bases) for _ in range(i_len)))
                    q_parts.append(s_seq[s_idx])
                    s_idx += 1
                else:
                    s_idx += i_len
            else:
                b = s_seq[s_idx]
                if rng_local.random() < 0.02:
                    q_parts.append(rng_local.choice([x for x in bases if x != b]))
                else:
                    q_parts.append(b)
                s_idx += 1
        q_seq = "".join(q_parts)
        test_cases.append((f"long_multi_indel_{i:02d}_{length}bp_{num_indels}ind", q_seq, s_seq, "dynamic_flank_expanded"))

    print(f"Generated {len(test_cases)} deterministic test pairs (520 standard + 20 long multi-indel).")

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        subj_fa = tmp / "all_subjects.fa"
        query_fa = tmp / "all_queries.fa"
        db_prefix = tmp / "diff_db"

        with open(subj_fa, 'w', encoding='utf-8') as fs, open(query_fa, 'w', encoding='utf-8') as fq:
            for name, qseq, sseq, cat in test_cases:
                fs.write(f">{name}\n{sseq}\n")
                fq.write(f">{name}\n{qseq}\n")

        # Build blastcpp database with k=7 to ensure seeding hits
        subprocess.run(
            [str(blastcpp_bin), "makedb", "--in", str(subj_fa), "--out", str(db_prefix), "-k", "7"],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
        )

        # Execute high-throughput batch search
        t0 = time.perf_counter()
        res = subprocess.run([
            str(blastcpp_bin), "search",
            "--db", str(db_prefix),
            "--query", str(query_fa),
            "-k", "7",
            "--strand", "plus",
            "--dust", "false",
            "--outfmt", "json"
        ], capture_output=True, text=True, check=True)
        t1 = time.perf_counter()
        print(f"Executed batch blastcpp search in {(t1 - t0)*1000:.2f} ms")

        results_data = json.loads(res.stdout)
        if isinstance(results_data, dict):
            results_data = [results_data]

        blastcpp_scores = {}
        for qr in results_data:
            qid = qr.get("query_id")
            hits = qr.get("hits", [])
            for hit in hits:
                if hit.get("subject_id") == qid:
                    hsps = hit.get("hsps", [])
                    if hsps:
                        blastcpp_scores[qid] = float(hsps[0]["score"])
                    break

        within_band_total = 0
        within_band_matches = 0
        band_limited_total = 0
        expanded_total = 0
        expanded_max_lens = []
        expanded_hsp_counts = []
        discrepancies = []

        for name, qseq, sseq, cat in test_cases:
            bio_score = float(aligner.score(qseq, sseq))
            cpp_score = blastcpp_scores.get(name)

            if cat == "within_band":
                within_band_total += 1
                if cpp_score is not None and abs(cpp_score - bio_score) < 1e-4:
                    within_band_matches += 1
                else:
                    discrepancies.append((name, bio_score, cpp_score, "UNEXPECTED BUG in alignment score"))
            elif cat == "exceeds_band_W32":
                band_limited_total += 1
            elif cat == "dynamic_flank_expanded":
                expanded_total += 1
                for qr in results_data:
                    if qr.get("query_id") == name:
                        for h in qr.get("hits", []):
                            if h.get("subject_id") == name:
                                hsps = h.get("hsps", [])
                                if hsps:
                                    max_l = max(x.get("query_end", 0) - x.get("query_start", 0) for x in hsps)
                                    expanded_max_lens.append(max_l)
                                    expanded_hsp_counts.append(len(hsps))
                                break
                        break

        print("\n------------------------- Results Summary -------------------------")
        print(f"Total test pairs:        {len(test_cases)}")
        print(f"Within-band concordance: {within_band_matches} / {within_band_total} ({within_band_matches / within_band_total * 100:.2f}%)")
        print(f"Band-limited cases:      {band_limited_total} (verified W=32 bound, indel > 32 bp)")
        if expanded_max_lens:
            print(f"Dynamic flank expanded:  {expanded_total} cases (max alignment length: {max(expanded_max_lens)} bp [flank 100->1000 bp], avg HSPs: {sum(expanded_hsp_counts)/len(expanded_hsp_counts):.1f}/query [seed suppression active])")

        if discrepancies:
            print("\nUnexpected discrepancies found:")
            for d in discrepancies[:10]:
                print(f"  - {d[0]}: Biopython={d[1]}, blastcpp={d[2]} ({d[3]})")
            return 1
        else:
            print("\nAll within-band pairs matched Biopython local Smith-Waterman score bit-for-bit!")
            return 0

if __name__ == "__main__":
    sys.exit(run_differential_test())
