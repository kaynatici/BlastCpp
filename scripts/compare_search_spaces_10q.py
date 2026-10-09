import subprocess
import math
import re
from pathlib import Path

# Create 10 fixed queries of varying lengths against lambda_phage (48,502 bp)
queries_info = [
    (100, "q01_100bp"),
    (150, "q02_150bp"),
    (200, "q03_200bp"),
    (250, "q04_250bp"),
    (300, "q05_300bp"),
    (350, "q06_350bp"),
    (400, "q07_400bp"),
    (450, "q08_450bp"),
    (500, "q09_500bp"),
    (600, "q10_600bp")
]

# Read lambda phage first bases
with open("data/lambda_phage.fasta", "r") as f:
    lambda_seq = "".join(line.strip() for line in f if not line.startswith(">"))

db_len = len(lambda_seq) # 48502 bp, 1 seq
num_seqs = 1

# blastcpp effective length function
def blastcpp_effective_lengths(m_orig, n_orig, n_seqs, K=0.410, H=0.780):
    l = 0.0
    for _ in range(30):
        m_eff = max(1.0, m_orig - l)
        n_eff = max(1.0, n_orig - n_seqs * l)
        ss = K * m_eff * n_eff
        l_next = math.log(max(1.0, ss)) / H
        if abs(l_next - l) < 1e-6:
            l = l_next
            break
        l = l_next
    m_eff = max(1.0, m_orig - l)
    n_eff = max(1.0, n_orig - n_seqs * l)
    return l, m_eff, n_eff, m_eff * n_eff

print(f"Database: lambda_phage ({db_len} bp, {num_seqs} sequence)\n")
print(f"{'Query ID':12s} | {'Len':4s} | {'BLAST+ m_eff':12s} {'cpp m_eff':10s} | {'BLAST+ n_eff':12s} {'cpp n_eff':10s} | {'BLAST+ ss':12s} {'cpp ss':10s} | {'ss Ratio':8s} | {'BLAST+ L_adj':12s} {'cpp L_adj':10s}")
print("-" * 120)

for q_len, q_name in queries_info:
    q_seq = lambda_seq[:q_len]
    q_file = Path(f"/tmp/{q_name}.fasta")
    with open(q_file, "w") as f:
        f.write(f">{q_name}\n{q_seq}\n")

    cmd = [
        "blastn", "-db", "data/lambda_phage", "-query", str(q_file),
        "-outfmt", "0", "-dust", "no", "-word_size", "11",
        "-reward", "2", "-penalty", "-3", "-gapopen", "5", "-gapextend", "2"
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    out0 = res.stdout

    # Parse from BLAST+ stats block
    bn_m_eff = None
    bn_n_eff = None
    bn_ss = None
    bn_ladj = None

    for line in out0.splitlines():
        if "Effective search space used:" in line:
            bn_ss = int(line.split(":")[-1].strip().replace(",", ""))
        elif "Effective search space:" in line:
            bn_ss = int(line.split(":")[-1].strip().replace(",", ""))
        elif "Length adjustment:" in line:
            bn_ladj = int(line.split(":")[-1].strip().replace(",", ""))

    # Compute blastcpp
    cpp_ladj, cpp_m_eff, cpp_n_eff, cpp_ss = blastcpp_effective_lengths(q_len, db_len, num_seqs)

    ratio = cpp_ss / bn_ss if bn_ss else 0.0

    print(f"{q_name:12s} | {q_len:4d} | {str(bn_m_eff):12s} {cpp_m_eff:10.2f} | {str(bn_n_eff):12s} {cpp_n_eff:10.2f} | {str(bn_ss):12s} {int(cpp_ss):10d} | {ratio:8.4f} | {str(bn_ladj):12s} {cpp_ladj:10.2f}")

# Also compare with E-value on a matching HSP
print("\n--- Comparing E-value on identical top self-hit ---")
print(f"{'Query ID':12s} | {'Bitscore':8s} | {'BLAST+ E-value':15s} | {'blastcpp E-value':15s} | {'E-value Ratio (cpp / bn)':25s}")
print("-" * 85)

for q_len, q_name in queries_info[:5]:
    q_file = Path(f"/tmp/{q_name}.fasta")
    cmd_bn6 = [
        "blastn", "-db", "data/lambda_phage", "-query", str(q_file),
        "-outfmt", "6 bitscore evalue", "-dust", "no", "-word_size", "11",
        "-reward", "2", "-penalty", "-3", "-gapopen", "5", "-gapextend", "2"
    ]
    res_bn6 = subprocess.run(cmd_bn6, capture_output=True, text=True, check=True)
    bn_bits, bn_evalue = res_bn6.stdout.strip().splitlines()[0].split("\t")
    bn_bits = float(bn_bits)
    bn_evalue = float(bn_evalue)

    cmd_cpp6 = [
        "./build/blastcpp", "search", "--db", "data/lambda_phage.bidx", "--query", str(q_file),
        "--outfmt", "6", "--dust", "no", "--word-size", "11",
        "--reward", "2", "--penalty", "-3", "--gapopen", "5", "--gapextend", "2"
    ]
    res_cpp6 = subprocess.run(cmd_cpp6, capture_output=True, text=True, check=True)
    parts = res_cpp6.stdout.strip().splitlines()[0].split("\t")
    cpp_evalue = float(parts[10])
    cpp_bits = float(parts[11])

    e_ratio = cpp_evalue / bn_evalue if bn_evalue > 0 else 0.0
    print(f"{q_name:12s} | {cpp_bits:8.1f} | {bn_evalue:15.2e} | {cpp_evalue:15.2e} | {e_ratio:25.4f}")
