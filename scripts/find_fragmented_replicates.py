import subprocess
import json
from pathlib import Path
from collections import defaultdict

data_dir = Path("data/sensitivity")
bidx_file = data_dir / "synth_db_5mb.bidx"
query_fasta = data_dir / "queries_80pct.fasta"
out_tsv = data_dir / "blastcpp_80pct_standard.tsv"

print("Running blastcpp search on 80% queries...")
subprocess.run([
    "./build/blastcpp", "search",
    "--db", str(bidx_file),
    "--query", str(query_fasta),
    "--outfmt", "6",
    "--evalue", "10",
    "--dust", "false",
    "--strand", "both",
    "-o", str(out_tsv)
], check=True)

with open("data/sensitivity_truth.json") as f:
    truth = json.load(f)

# Parse TSV
hits_by_qid = defaultdict(list)
with open(out_tsv) as f:
    for line in f:
        if not line.strip() or line.startswith("#"):
            continue
        p = line.split("\t")
        qid = p[0]
        qstart, qend = int(p[6]), int(p[7])
        sstart, send = int(p[8]), int(p[9])
        strand = "Plus" if sstart <= send else "Minus"
        smin, smax = min(sstart, send), max(sstart, send)
        bits = float(p[11])
        hits_by_qid[qid].append({
            "qstart": qstart, "qend": qend,
            "sstart": sstart, "send": send,
            "smin": smin, "smax": smax,
            "strand": strand, "bits": bits
        })

print("\n=== Finding Fragmented Replicates (Top-HSP < 50% but Union >= 50%) ===")
fragmented = []
for qlen in [100, 300, 1000]:
    cell_truth = [t for t in truth if t["target_length"] == qlen and abs(t["target_identity"] - 0.80) < 1e-4]
    for t in cell_truth:
        qid = t["query_id"]
        t_min, t_max = t["sstart"], t["send"]
        t_len = t["target_length"]
        q_hits = [h for h in hits_by_qid[qid] if h["strand"] == t["strand"]]
        if not q_hits:
            continue
        
        top_h = q_hits[0]
        top_cov = max(0, min(top_h["smax"], t_max) - max(top_h["smin"], t_min) + 1) / t_len
        
        covered = set()
        for h in q_hits:
            c_start = max(h["smin"], t_min)
            c_end = min(h["smax"], t_max)
            if c_end >= c_start:
                covered.update(range(c_start, c_end + 1))
        union_cov = len(covered) / t_len
        
        if top_cov < 0.50 and union_cov >= 0.50:
            fragmented.append((t, top_cov, union_cov, q_hits))
            print(f"Fragmented: {qid} (Len {qlen}): Top={top_cov*100:.1f}%, Union={union_cov*100:.1f}%, Num HSPs={len(q_hits)}")

print(f"\nTotal fragmented replicates found: {len(fragmented)}")
