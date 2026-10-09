import subprocess
import math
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

# Parse blastcpp: qseqid(0), sseqid(1), pident(2), len(3), mis(4), gap(5), qstart(6), qend(7), sstart(8), send(9), evalue(10), bitscore(11)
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

print(f"{'Query ID':25s} | {'Raw S':5s} | {'Parity':6s} | {'BN Eval':10s} | {'CPP Eval':10s} | {'Ratio (cpp/bn)':14s}")
print("-" * 80)
even_ratios = []
odd_ratios = []

for qid, score, parity, bitscore, bn_e, cpp_e, ratio in parity_data:
    if parity == "EVEN":
        even_ratios.append(ratio)
    else:
        odd_ratios.append(ratio)
    if bn_e > 1e-4: # show noise hits where difference is visible
        print(f"{qid:25s} | {score:5d} | {parity:6s} | {bn_e:10.4f} | {cpp_e:10.4f} | {ratio:14.4f}")

print("\n--- SUMMARY FOR 34 MUTUAL HITS ---")
if even_ratios:
    print(f"EVEN Raw Score S (N={len(even_ratios)}): Mean E-ratio = {sum(even_ratios)/len(even_ratios):.4f}, Min = {min(even_ratios):.4f}, Max = {max(even_ratios):.4f}")
if odd_ratios:
    print(f"ODD  Raw Score S (N={len(odd_ratios)}):  Mean E-ratio = {sum(odd_ratios)/len(odd_ratios):.4f}, Min = {min(odd_ratios):.4f}, Max = {max(odd_ratios):.4f}")

# 2. Test with 2,000 noise hits from random queries
print("\n" + "=" * 80)
print("TESTING E-VALUE RATIO BY RAW SCORE PARITY: 2,000 NOISE HITS")
print("=" * 80)

# Use calib queries against calib 1Mb db
q_calib = "/tmp/calib_q1000.fasta"
db_calib_bn = "/tmp/calib_db_blastn"
db_calib_cpp = "/tmp/calib_1mb_k11.bidx"

if Path(q_calib).exists() and Path(db_calib_bn + ".nhr").exists():
    res_bn_noise = subprocess.run([
        "blastn", "-db", db_calib_bn, "-query", q_calib,
        "-task", "blastn", "-word_size", "11", "-reward", "2", "-penalty", "-3",
        "-gapopen", "5", "-gapextend", "2", "-dust", "no", "-evalue", "10",
        "-strand", "both", "-outfmt", "6 qseqid sseqid score bitscore evalue sstart send"
    ], capture_output=True, text=True, check=True)

    res_cpp_noise = subprocess.run([
        "./build/blastcpp", "search", "--db", db_calib_cpp, "--query", q_calib,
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

    for line in res_bn_noise.stdout.strip().splitlines()[:2000]:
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

    print(f"Matched noise hits: {matched_noise}")
    if noise_even_ratios:
        print(f"EVEN Raw Score S (N={len(noise_even_ratios)}): Mean E-ratio = {sum(noise_even_ratios)/len(noise_even_ratios):.4f}, Min = {min(noise_even_ratios):.4f}, Max = {max(noise_even_ratios):.4f}")
    if noise_odd_ratios:
        print(f"ODD  Raw Score S (N={len(noise_odd_ratios)}):  Mean E-ratio = {sum(noise_odd_ratios)/len(noise_odd_ratios):.4f}, Min = {min(noise_odd_ratios):.4f}, Max = {max(noise_odd_ratios):.4f}")
