import subprocess
import json
import math
from pathlib import Path
from collections import defaultdict

data_dir = Path("data/sensitivity")
bidx_file = data_dir / "synth_db_5mb.bidx"
query_fasta = data_dir / "queries_80pct.fasta"
out_default = data_dir / "blastcpp_80pct_default.tsv"
out_reextended = data_dir / "blastcpp_80pct_reextended.tsv"

print("Running full 80% cells under default parameters (flank 100)...")
subprocess.run([
    "./build/blastcpp", "search",
    "--db", str(bidx_file),
    "--query", str(query_fasta),
    "--outfmt", "6", "--dust", "false", "--strand", "both", "--evalue", "10",
    "-o", str(out_default)
], check=True)

print("Running full 80% cells with re-extended flank 1000 (final X-drop 100 bits equivalent)...")
subprocess.run([
    "./build/blastcpp", "search",
    "--db", str(bidx_file),
    "--query", str(query_fasta),
    "--outfmt", "6", "--dust", "false", "--strand", "both", "--evalue", "10",
    "--flank", "1000",
    "-o", str(out_reextended)
], check=True)

with open("data/sensitivity_truth.json") as f:
    truth = json.load(f)

def wilson(k, n, z=1.96):
    if n == 0:
        return 0.0, 0.0, 0.0
    p = k / n
    denom = 1.0 + z**2 / n
    center = (p + z**2 / (2 * n)) / denom
    margin = (z * math.sqrt(p * (1 - p) / n + z**2 / (4 * n**2))) / denom
    return p, max(0.0, center - margin), min(1.0, center + margin)

def evaluate(tsv_path):
    hits_by_qid = defaultdict(list)
    with open(tsv_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split("\t")
            qid = p[0]
            sstart, send = int(p[8]), int(p[9])
            smin, smax = min(sstart, send), max(sstart, send)
            strand = "Plus" if sstart <= send else "Minus"
            hits_by_qid[qid].append({"smin": smin, "smax": smax, "strand": strand})
    
    results = {}
    for q_len in [100, 300, 1000]:
        cell_truth = [t for t in truth if t["target_length"] == q_len and abs(t["target_identity"] - 0.80) < 1e-4]
        n_total = len(cell_truth)
        top_found = 0
        any_found = 0
        union_found = 0
        for t in cell_truth:
            qid = t["query_id"]
            t_min, t_max = t["sstart"], t["send"]
            t_len = t["target_length"]
            q_hits = [h for h in hits_by_qid[qid] if h["strand"] == t["strand"]]
            if not q_hits:
                continue
            # Top
            top_h = q_hits[0]
            if max(0, min(top_h["smax"], t_max) - max(top_h["smin"], t_min) + 1) / t_len >= 0.50:
                top_found += 1
            # Any
            if any(max(0, min(h["smax"], t_max) - max(h["smin"], t_min) + 1) / t_len >= 0.50 for h in q_hits):
                any_found += 1
            # Union
            covered = set()
            for h in q_hits:
                c_start = max(h["smin"], t_min)
                c_end = min(h["smax"], t_max)
                if c_end >= c_start:
                    covered.update(range(c_start, c_end + 1))
            if len(covered) / t_len >= 0.50:
                union_found += 1
        results[q_len] = (top_found, any_found, union_found, n_total)
    return results

res_def = evaluate(out_default)
res_reext = evaluate(out_reextended)

print("\n=== SENSITIVITY BEFORE vs AFTER RE-EXTENSION (80% Cells, N=200 each) ===")
for qlen in [100, 300, 1000]:
    d_top, d_any, d_uni, n = res_def[qlen]
    r_top, r_any, r_uni, _ = res_reext[qlen]
    print(f"\nLength {qlen} bp / 80% (N={n}):")
    p_dt, l_dt, u_dt = wilson(d_top, n)
    p_rt, l_rt, u_rt = wilson(r_top, n)
    print(f"  Top-HSP:   Before: {d_top}/{n} = {p_dt*100:.1f}% [{l_dt*100:.1f}..{u_dt*100:.1f}%]  -->  After: {r_top}/{n} = {p_rt*100:.1f}% [{l_rt*100:.1f}..{u_rt*100:.1f}%]")
    p_da, l_da, u_da = wilson(d_any, n)
    p_ra, l_ra, u_ra = wilson(r_any, n)
    print(f"  Any-HSP:   Before: {d_any}/{n} = {p_da*100:.1f}% [{l_da*100:.1f}..{u_da*100:.1f}%]  -->  After: {r_any}/{n} = {p_ra*100:.1f}% [{l_ra*100:.1f}..{u_ra*100:.1f}%]")
    p_du, l_du, u_du = wilson(d_uni, n)
    p_ru, l_ru, u_ru = wilson(r_uni, n)
    print(f"  Union-HSP: Before: {d_uni}/{n} = {p_du*100:.1f}% [{l_du*100:.1f}..{u_du*100:.1f}%]  -->  After: {r_uni}/{n} = {p_ru*100:.1f}% [{l_ru*100:.1f}..{u_ru*100:.1f}%]")
