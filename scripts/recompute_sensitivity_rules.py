#!/usr/bin/env python3
import json
import math
from pathlib import Path
from collections import defaultdict

def wilson(k, n, z=1.96):
    if n == 0:
        return 0.0, 0.0, 0.0
    p = k / n
    denom = 1.0 + z**2 / n
    center = (p + z**2 / (2 * n)) / denom
    margin = (z * math.sqrt(p * (1 - p) / n + z**2 / (4 * n**2))) / denom
    return p, max(0.0, center - margin), min(1.0, center + margin)

truth_file = Path("data/sensitivity_truth.json")
if not truth_file.exists():
    print(f"Error: {truth_file} does not exist.")
    exit(1)

with open(truth_file) as f:
    truth = json.load(f)

for tool, out_path in [('blastcpp', '/tmp/sens_out_blastcpp.tsv'), ('blastn', '/tmp/sens_out_blastn.tsv')]:
    if not Path(out_path).exists():
        print(f"File {out_path} not found.")
        continue
    hits_by_qid = defaultdict(list)
    with open(out_path) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            p = line.split('\t')
            qid = p[0]
            sstart, send = int(p[8]), int(p[9])
            smin, smax = min(sstart, send), max(sstart, send)
            strand = 'Plus' if sstart <= send else 'Minus'
            bits = float(p[11])
            hits_by_qid[qid].append({'smin': smin, 'smax': smax, 'strand': strand, 'bits': bits})

    print(f"\n==================== {tool.upper()} ====================")
    for q_len in [100, 300, 1000]:
        cell_truth = [t for t in truth if t['target_length'] == q_len and abs(t['target_identity'] - 0.80) < 1e-4]
        n_total = len(cell_truth)

        top_found = 0
        any_found = 0
        union_found = 0

        for t in cell_truth:
            qid = t['query_id']
            t_min, t_max = t['sstart'], t['send']
            t_len = t['target_length']
            q_hits = [h for h in hits_by_qid[qid] if h['strand'] == t['strand']]

            if not q_hits:
                continue

            # 1. Top HSP (first hit in outfmt 6)
            top_h = q_hits[0]
            inter_top = max(0, min(top_h['smax'], t_max) - max(top_h['smin'], t_min) + 1)
            if inter_top / t_len >= 0.50:
                top_found += 1

            # 2. Any HSP (any hit >= 50% overlap)
            any_ok = False
            for h in q_hits:
                inter = max(0, min(h['smax'], t_max) - max(h['smin'], t_min) + 1)
                if inter / t_len >= 0.50:
                    any_ok = True
                    break
            if any_ok:
                any_found += 1

            # 3. Union of HSPs (union coverage >= 50%)
            covered = set()
            for h in q_hits:
                c_start = max(h['smin'], t_min)
                c_end = min(h['smax'], t_max)
                if c_end >= c_start:
                    covered.update(range(c_start, c_end + 1))
            if len(covered) / t_len >= 0.50:
                union_found += 1

        p_top, l_top, u_top = wilson(top_found, n_total)
        p_any, l_any, u_any = wilson(any_found, n_total)
        p_uni, l_uni, u_uni = wilson(union_found, n_total)

        print(f"{q_len}bp / 80% (N={n_total}):")
        print(f"  (a) Top-HSP:   {top_found:3d}/{n_total} = {p_top*100:5.1f}% [95% CI: {l_top*100:4.1f}% - {u_top*100:4.1f}%]")
        print(f"  (b) Any-HSP:   {any_found:3d}/{n_total} = {p_any*100:5.1f}% [95% CI: {l_any*100:4.1f}% - {u_any*100:4.1f}%]")
        print(f"  (c) Union-HSP: {union_found:3d}/{n_total} = {p_uni*100:5.1f}% [95% CI: {l_uni*100:4.1f}% - {u_uni*100:4.1f}%]")
