import subprocess
import math
import random
from pathlib import Path

# 1. Test the 34 mutual hits from Part 9 validation
print("=" * 80)
print("TESTING E-VALUE RATIO BY RAW SCORE PARITY: 34 MUTUAL HITS")
print("=" * 80)

q_fasta = "data/planted_queries.fasta"
db_blastn = "data/lambda_phage"
db_cpp = "data/lambda_phage.bidx"

res_bn = subprocess.run([
    "blastn", "-db", db_blastn, "-query", q_fasta,
    "-task", "blastn", "-word_size", "11", "-reward", "2", "-penalty", "-3",
    "-gapopen", "5", "-gapextend", "2", "-dust", "no", "-evalue", "10",
    "-strand", "both", "-outfmt", "6 qseqid sseqid score bitscore evalue sstart send"
], capture_output=True, text=True, check=True)

res_cpp = subprocess.run([
    "./build/blastcpp", "search", "--db", db_cpp, "--query", q_fasta,
    "--word-size", "11", "--reward", "2", "--penalty", "-3",
    "--gapopen", "5", "--gapextend", "2", "--dust", "no", "--evalue", "10",
    "--strand", "both", "--outfmt", "6"
], capture_output=True, text=True, check=True)

cpp_hits = {}
for line in res_cpp.stdout.strip().splitlines():
    p = line.split("\t")
    key = (p[0], min(int(p[8]), int(p[9])), max(int(p[8]), int(p[9])))
    cpp_hits[key] = {
        "evalue": float(p[10]),
        "bitscore": float(p[11])
    }

parity_data = []

for line in res_bn.stdout.strip().splitlines():
    p = line.split("\t")
    qid = p[0]
    score = int(p[2])
    bitscore = float(p[3])
    evalue = float(p[4])
    sstart, send = int(p[5]), int(p[6])
    key = (qid, min(sstart, send), max(sstart, send))
    if key in cpp_hits:
        cpp_e = cpp_hits[key]["evalue"]
        ratio = cpp_e / evalue if evalue > 0 else 1.0
        parity = "EVEN" if (score % 2 == 0) else "ODD"
        parity_data.append((qid, score, parity, bitscore, evalue, cpp_e, ratio))

even_ratios = [r for _, _, p, _, _, _, r in parity_data if p == "EVEN"]
odd_ratios = [r for _, _, p, _, _, _, r in parity_data if p == "ODD"]

print(f"EVEN Raw Score S (N={len(even_ratios)}): Mean E-ratio = {sum(even_ratios)/len(even_ratios):.4f}, Min = {min(even_ratios):.4f}, Max = {max(even_ratios):.4f}")
print(f"ODD  Raw Score S (N={len(odd_ratios)}):  Mean E-ratio = {sum(odd_ratios)/len(odd_ratios):.4f}, Min = {min(odd_ratios):.4f}, Max = {max(odd_ratios):.4f}")

# 2. Test with >= 2,000 noise hits from random queries
print("\n" + "=" * 80)
print("TESTING E-VALUE RATIO BY RAW SCORE PARITY: >= 2,000 NOISE HITS")
print("=" * 80)

# Generate 800 random queries (lengths 150-400 bp) against lambda_phage
rng = random.Random(42)
bases = ['A', 'C', 'G', 'T']
q_noise_path = Path("/tmp/noise_queries.fasta")
with open(q_noise_path, "w") as f:
    for i in range(800):
        qlen = rng.randint(150, 400)
        qseq = "".join(rng.choice(bases) for _ in range(qlen))
        f.write(f">noise_q{i:04d}_len{qlen}\n{qseq}\n")

res_bn_noise = subprocess.run([
    "blastn", "-db", db_blastn, "-query", str(q_noise_path),
    "-task", "blastn", "-word_size", "11", "-reward", "2", "-penalty", "-3",
    "-gapopen", "5", "-gapextend", "2", "-dust", "no", "-evalue", "10",
    "-strand", "both", "-outfmt", "6 qseqid sseqid score bitscore evalue sstart send"
], capture_output=True, text=True, check=True)

res_cpp_noise = subprocess.run([
    "./build/blastcpp", "search", "--db", db_cpp, "--query", str(q_noise_path),
    "--word-size", "11", "--reward", "2", "--penalty", "-3",
    "--gapopen", "5", "--gapextend", "2", "--dust", "no", "--evalue", "10",
    "--strand", "both", "--outfmt", "6"
], capture_output=True, text=True, check=True)

cpp_noise_hits = {}
for line in res_cpp_noise.stdout.strip().splitlines():
    p = line.split("\t")
    key = (p[0], min(int(p[8]), int(p[9])), max(int(p[8]), int(p[9])))
    cpp_noise_hits[key] = {
        "evalue": float(p[10]),
        "bitscore": float(p[11])
    }

noise_even_ratios = []
noise_odd_ratios = []
matched_noise = 0

for line in res_bn_noise.stdout.strip().splitlines():
    p = line.split("\t")
    qid = p[0]
    score = int(p[2])
    evalue = float(p[4])
    sstart, send = int(p[5]), int(p[6])
    key = (qid, min(sstart, send), max(sstart, send))
    if key in cpp_noise_hits:
        cpp_e = cpp_noise_hits[key]["evalue"]
        if evalue > 0:
            matched_noise += 1
            ratio = cpp_e / evalue
            if score % 2 == 0:
                noise_even_ratios.append(ratio)
            else:
                noise_odd_ratios.append(ratio)

print(f"Total matched noise hits: {matched_noise}")
if noise_even_ratios:
    print(f"EVEN Raw Score S (N={len(noise_even_ratios)}): Mean E-ratio = {sum(noise_even_ratios)/len(noise_even_ratios):.4f}, Min = {min(noise_even_ratios):.4f}, Max = {max(noise_even_ratios):.4f}")
if noise_odd_ratios:
    print(f"ODD  Raw Score S (N={len(noise_odd_ratios)}):  Mean E-ratio = {sum(noise_odd_ratios)/len(noise_odd_ratios):.4f}, Min = {min(noise_odd_ratios):.4f}, Max = {max(noise_odd_ratios):.4f}")

# Distribution of scores and ratios
print("\nScore-level breakdown of noise hits:")
from collections import defaultdict
score_ratios = defaultdict(list)
for line in res_bn_noise.stdout.strip().splitlines():
    p = line.split("\t")
    key = (p[0], min(int(p[5]), int(p[6])), max(int(p[5]), int(p[6])))
    if key in cpp_noise_hits:
        score = int(p[2])
        bn_e = float(p[4])
        cpp_e = cpp_noise_hits[key]["evalue"]
        if bn_e > 0:
            score_ratios[score].append(cpp_e / bn_e)

for sc in sorted(score_ratios.keys()):
    r_list = score_ratios[sc]
    mean_r = sum(r_list) / len(r_list)
    parity = "EVEN" if sc % 2 == 0 else "ODD"
    print(f"  Raw Score S={sc:2d} ({parity:4s}): N={len(r_list):4d} hits | Mean E-ratio = {mean_r:.4f}")
