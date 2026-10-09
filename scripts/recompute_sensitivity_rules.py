import json
import math
import subprocess
from pathlib import Path
from scripts.sensitivity_experiment import (
    generate_random_db,
    generate_planted_queries,
    wilson_interval
)

def interval_union_length(intervals):
    if not intervals:
        return 0
    intervals = sorted(intervals)
    merged = [intervals[0]]
    for cur in intervals[1:]:
        prev_s, prev_e = merged[-1]
        if cur[0] <= prev_e:
            merged[-1] = (prev_s, max(prev_e, cur[1]))
        else:
            merged.append(cur)
    return sum(e - s + 1 for s, e in merged)

def main():
    exp_dir = Path("/tmp/rule_eval")
    exp_dir.mkdir(parents=True, exist_ok=True)

    db_fasta = exp_dir / "synth_db.fasta"
    query_fasta = exp_dir / "planted_queries.fasta"
    truth_json = exp_dir / "truth.json"

    print("1. Generating 5 Mb DB...")
    db_seq = generate_random_db(db_fasta, length=5_000_000, seed=42)

    print("2. Indexing DB...")
    db_cpp = exp_dir / "db_cpp"
    subprocess.run(["./build/blastcpp", "makedb", "--in", str(db_fasta), "--out", str(db_cpp), "--word-size", "11"],
                   check=True, stdout=subprocess.DEVNULL)

    print("3. Generating planted queries...")
    lengths = [100, 300, 1000]
    identities = [0.80, 0.90, 0.95, 0.99]
    truth_records = generate_planted_queries(
        db_seq, query_fasta, truth_json,
        lengths=lengths, identities=identities, replicates_per_cell=200, seed=12345
    )
    truth_map = {t["query_id"]: t for t in truth_records}

    print("4. Running search...")
    out_blastcpp = exp_dir / "res_blastcpp.tsv"
    subprocess.run([
        "./build/blastcpp", "search", "--db", str(db_cpp), "--query", str(query_fasta),
        "--outfmt", "6", "--evalue", "10", "--dust", "false", "--strand", "both",
        "--out", str(out_blastcpp)
    ], check=True)

    # Parse all HSPs per query
    all_hsps = {}
    with open(out_blastcpp) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 12:
                continue
            qid = parts[0]
            sstart = int(parts[8])
            send = int(parts[9])
            strand = "Plus" if sstart <= send else "Minus"
            smin = min(sstart, send)
            smax = max(sstart, send)
            hsp = {
                "smin": smin,
                "smax": smax,
                "strand": strand,
                "bitscore": float(parts[11]),
                "qstart": int(parts[6]),
                "qend": int(parts[7]),
                "sstart": sstart,
                "send": send
            }
            if qid not in all_hsps:
                all_hsps[qid] = []
            all_hsps[qid].append(hsp)

    # Evaluate cells: 300bp/80% and 1000bp/80%
    for target_len in [300, 1000]:
        cell_truth = [t for t in truth_records if t["target_length"] == target_len and abs(t["target_identity"] - 0.80) < 1e-4]
        n_total = len(cell_truth)

        # Rule 0: Top HSP >= 50%
        cnt_top = 0
        # Rule a: Any HSP >= 50%
        cnt_any = 0
        # Rule b: Union of HSPs >= 50%
        cnt_union = 0

        miss_top = []
        miss_any = []
        miss_union = []

        for t in cell_truth:
            qid = t["query_id"]
            hsps = all_hsps.get(qid, [])
            # Filter matching strand
            matching_hsps = [h for h in hsps if h["strand"] == t["strand"]]

            # Rule 0 (top hit = first in TSV)
            top_ok = False
            if hsps and hsps[0]["strand"] == t["strand"]:
                inter = max(0, min(hsps[0]["smax"], t["send"]) - max(hsps[0]["smin"], t["sstart"]) + 1)
                if inter / float(target_len) >= 0.50:
                    top_ok = True
            if top_ok:
                cnt_top += 1
            else:
                miss_top.append(qid)

            # Rule a (any HSP)
            any_ok = False
            for h in matching_hsps:
                inter = max(0, min(h["smax"], t["send"]) - max(h["smin"], t["sstart"]) + 1)
                if inter / float(target_len) >= 0.50:
                    any_ok = True
                    break
            if any_ok:
                cnt_any += 1
            else:
                miss_any.append(qid)

            # Rule b (union of matching HSPs overlapping truth window)
            overlap_intervals = []
            for h in matching_hsps:
                inter_s = max(h["smin"], t["sstart"])
                inter_e = min(h["smax"], t["send"])
                if inter_s <= inter_e:
                    overlap_intervals.append((inter_s, inter_e))
            union_cov = interval_union_length(overlap_intervals)
            if union_cov / float(target_len) >= 0.50:
                cnt_union += 1
            else:
                miss_union.append(qid)

        p_top, lo_top, hi_top = wilson_interval(cnt_top, n_total)
        p_any, lo_any, hi_any = wilson_interval(cnt_any, n_total)
        p_uni, lo_uni, hi_uni = wilson_interval(cnt_union, n_total)

        print(f"\n================ Target Length {target_len} bp, Identity 80% (N={n_total}) ================")
        print(f"Top-HSP >= 50% rule: {cnt_top} / {n_total} ({p_top*100:.1f}%) [{lo_top*100:.1f}–{hi_top*100:.1f}%] - Misses: {miss_top}")
        print(f"Rule (a) Any HSP >= 50%: {cnt_any} / {n_total} ({p_any*100:.1f}%) [{lo_any*100:.1f}–{hi_any*100:.1f}%] - Misses: {miss_any}")
        print(f"Rule (b) Union-of-HSPs >= 50%: {cnt_union} / {n_total} ({p_uni*100:.1f}%) [{lo_uni*100:.1f}–{hi_uni*100:.1f}%] - Misses: {miss_union}")

if __name__ == "__main__":
    main()
