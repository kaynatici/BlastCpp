import subprocess
import json
from pathlib import Path

frag_ids = [
    "sens_L300_ID80_R169_Minus",
    "sens_L1000_ID80_R015_Minus",
    "sens_L1000_ID80_R051_Minus",
    "sens_L1000_ID80_R075_Minus",
    "sens_L1000_ID80_R081_Minus",
    "sens_L1000_ID80_R115_Minus"
]

with open("data/sensitivity_truth.json") as f:
    truth_map = {t["query_id"]: t for t in json.load(f)}

# Extract queries
queries = {}
cur_id = None
cur_seq = []
with open("data/sensitivity/queries_80pct.fasta") as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            if cur_id:
                queries[cur_id] = "".join(cur_seq)
            cur_id = line[1:].split()[0]
            cur_seq = []
        else:
            cur_seq.append(line)
    if cur_id:
        queries[cur_id] = "".join(cur_seq)

frag_fasta = Path("/tmp/frag_queries.fasta")
with open(frag_fasta, "w") as f:
    for qid in frag_ids:
        f.write(f">{qid}\n{queries[qid]}\n")

# Run blastn
cmd_bn = [
    "blastn", "-db", "data/sensitivity/synth_db_5mb_blastn",
    "-query", str(frag_fasta),
    "-task", "blastn", "-word_size", "11",
    "-reward", "2", "-penalty", "-3", "-gapopen", "5", "-gapextend", "2",
    "-dust", "no", "-strand", "both", "-evalue", "10",
    "-outfmt", "6 qseqid sseqid score bitscore evalue length qstart qend sstart send"
]
res = subprocess.run(cmd_bn, capture_output=True, text=True, check=True)

print("=== BLAST+ results on the 6 fragmented replicates ===")
for line in res.stdout.splitlines():
    print(" ", line)
