from pathlib import Path
from collections import defaultdict

def analyze_hits(tsv_path):
    query_hsps = defaultdict(list)
    with open(tsv_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            q = parts[0]
            e = float(parts[10])
            s = float(parts[11]) # bit score
            qstart = int(parts[6])
            qend = int(parts[7])
            sstart = int(parts[8])
            send = int(parts[9])
            if e <= 1.0:
                query_hsps[q].append((e, s, qstart, qend, sstart, send))
    
    total_hsps = sum(len(v) for v in query_hsps.values())
    queries_with_hit = len(query_hsps)
    multi_hsp_queries = sum(1 for v in query_hsps.values() if len(v) > 1)
    
    return total_hsps, queries_with_hit, multi_hsp_queries, query_hsps

cpp_tot, cpp_q, cpp_multi, cpp_hsps = analyze_hits("/tmp/out_cpp_k8.tsv")
bn_tot, bn_q, bn_multi, bn_hsps = analyze_hits("/tmp/out_bn_k8.tsv")

print(f"blastcpp (k=8, E<=1): Total HSPs={cpp_tot}, Queries with >=1 hit={cpp_q}, Queries with >1 hit={cpp_multi}")
print(f"blastn   (k=8, E<=1): Total HSPs={bn_tot}, Queries with >=1 hit={bn_q}, Queries with >1 hit={bn_multi}")

# Mutual queries
cpp_qset = set(cpp_hsps.keys())
bn_qset = set(bn_hsps.keys())
print(f"Queries hit by both: {len(cpp_qset & bn_qset)}")
print(f"Queries hit by blastcpp only: {len(cpp_qset - bn_qset)}")
print(f"Queries hit by blastn only: {len(bn_qset - cpp_qset)}")
