import subprocess
import re
from pathlib import Path

# Database is data/lambda_phage (48,502 bp, 1 sequence)
with open("data/lambda_phage.fasta", "r") as f:
    seq = "".join(line.strip() for line in f if not line.startswith(">"))

db_len = len(seq)
assert db_len == 48502, f"Expected 48502 bp, got {db_len}"

query_lens = [100, 200, 300, 400, 500, 600, 700, 800, 900, 1000]

print(f"Database: data/lambda_phage, length = {db_len} bp, 1 sequence\n")

for qlen in query_lens:
    qseq = seq[:qlen]
    qpath = Path(f"/tmp/q_{qlen}bp.fasta")
    qpath.write_text(f">query_{qlen}\n{qseq}\n")
    
    cmd = [
        "blastn", "-db", "data/lambda_phage", "-query", str(qpath),
        "-outfmt", "0", "-dust", "no", "-word_size", "11",
        "-reward", "2", "-penalty", "-3", "-gapopen", "5", "-gapextend", "2"
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    out = res.stdout
    
    print(f"=== Query length {qlen} bp ===")
    for line in out.splitlines():
        if any(term in line for term in [
            "Length of query:",
            "Length of database:",
            "Effective search space used:",
            "Effective length of query:",
            "Effective length of database:",
            "Effective search space:",
            "Length adjustment:"
        ]):
            print(f"  {line.strip()}")
    print()
