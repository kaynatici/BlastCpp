import json
from collections import defaultdict
from pathlib import Path

out_tsv = Path("data/sensitivity/blastcpp_80pct_standard.tsv")
with open("data/sensitivity_truth.json") as f:
    truth = {t["query_id"]: t for t in json.load(f)}

hits = defaultdict(list)
with open(out_tsv) as f:
    for line in f:
        if not line.strip() or line.startswith("#"):
            continue
        p = line.split("\t")
        qid = p[0]
        qstart, qend = int(p[6]), int(p[7])
        sstart, send = int(p[8]), int(p[9])
        strand = "Plus" if sstart <= send else "Minus"
        bits = float(p[11])
        hits[qid].append({
            "qstart": qstart, "qend": qend,
            "sstart": sstart, "send": send,
            "smin": min(sstart, send), "smax": max(sstart, send),
            "strand": strand, "bits": bits, "line": line.strip()
        })

r015_id = "sens_L1000_ID80_R015_Minus"
t015 = truth[r015_id]
print(f"=== Truth for {r015_id} ===")
print(f"Subject span: {t015['sstart']} .. {t015['send']} ({t015['strand']} strand, target_len={t015['target_length']})")
print("\nHSPs found by blastcpp:")
for i, h in enumerate(hits[r015_id]):
    qlen = abs(h['qend'] - h['qstart']) + 1
    slen = abs(h['send'] - h['sstart']) + 1
    print(f"  HSP {i+1}: Q: {h['qstart']}..{h['qend']} (len {qlen}), S: {h['sstart']}..{h['send']} (span {h['smin']}..{h['smax']}, len {slen}), bits={h['bits']}")

# Overlap between top 2 HSPs of R015
if len(hits[r015_id]) >= 2:
    h1 = hits[r015_id][0]
    h2 = hits[r015_id][1]
    q_ov = max(0, min(max(h1['qstart'], h1['qend']), max(h2['qstart'], h2['qend'])) - max(min(h1['qstart'], h1['qend']), min(h2['qstart'], h2['qend'])) + 1)
    s_ov = max(0, min(h1['smax'], h2['smax']) - max(h1['smin'], h2['smin']) + 1)
    len1 = h1['smax'] - h1['smin'] + 1
    len2 = h2['smax'] - h2['smin'] + 1
    shorter_len = min(len1, len2)
    print(f"\nOverlap between HSP 1 and HSP 2:")
    print(f"  HSP1 length = {len1}, HSP2 length = {len2}, shorter length = {shorter_len}")
    print(f"  Subject overlap = {s_ov} bp ({s_ov / shorter_len * 100:.1f}%)")
    print(f"  Query overlap   = {q_ov} bp")
