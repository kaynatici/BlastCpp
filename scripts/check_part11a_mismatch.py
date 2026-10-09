#!/usr/bin/env python3
import subprocess
from pathlib import Path

# Extract 800 bp from lambda phage
seq = ""
with open("data/lambda_phage.fasta") as f:
    for line in f:
        if line.startswith(">"):
            continue
        seq += line.strip()

q_path = Path("q_lambda.fasta")
with open(q_path, "w") as f:
    f.write(f">q_lambda_800bp\n{seq[:800]}\n")

print("1. Running with Part 11a verify_step4.py default CLI params:")
res_default = subprocess.run([
    "/usr/bin/blastn",
    "-query", "q_lambda.fasta",
    "-db", "data/lambda_phage",
    "-outfmt", "6 qseqid sseqid length score bitscore evalue",
    "-evalue", "10",
    "-word_size", "11"
], capture_output=True, text=True, check=True)
print(res_default.stdout.strip())

print("\n2. Running with explicit matched params (reward=2, penalty=-3, gapopen=5, gapextend=2):")
res_matched = subprocess.run([
    "/usr/bin/blastn",
    "-query", "q_lambda.fasta",
    "-db", "data/lambda_phage",
    "-outfmt", "6 qseqid sseqid length score bitscore evalue",
    "-reward", "2",
    "-penalty", "-3",
    "-gapopen", "5",
    "-gapextend", "2",
    "-evalue", "10",
    "-word_size", "11"
], capture_output=True, text=True, check=True)
print(res_matched.stdout.strip())

print("\n3. Running blastcpp search with same params:")
res_blastcpp = subprocess.run([
    "./build/blastcpp",
    "search",
    "--db", "data/lambda_phage",
    "--query", "q_lambda.fasta",
    "--outfmt", "6",
    "--reward", "2",
    "--penalty", "-3",
    "--gapopen", "5",
    "--gapextend", "2",
    "--evalue", "10",
    "--dust", "false"
], capture_output=True, text=True, check=True)
for line in res_blastcpp.stdout.splitlines():
    if "q_lambda_800bp" in line:
        parts = line.split("\t")
        print(f"blastcpp: len={parts[3]} score={parts[11]} bits (raw={int(parts[3])*2}) evalue={parts[10]}")
        break
