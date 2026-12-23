import subprocess
import math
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

table_rows = []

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

    bn_ss = None
    for line in out0.splitlines():
        if "Effective search space used:" in line:
            bn_ss = int(line.split(":")[-1].strip().replace(",", ""))

    # Find integer length adjustment l_bn such that (q_len - l_bn) * (db_len - l_bn) == bn_ss
    # Quadratic: l^2 - (m+n)l + mn - ss = 0
    # l = ((m+n) - sqrt((m+n)^2 - 4*(mn - ss))) / 2
    b = q_len + db_len
    c = q_len * db_len - bn_ss
    disc = b**2 - 4 * c
    l_bn = round((b - math.sqrt(disc)) / 2)
    bn_m_eff = q_len - l_bn
    bn_n_eff = db_len - l_bn

    # Compute blastcpp
    cpp_ladj, cpp_m_eff, cpp_n_eff, cpp_ss = blastcpp_effective_lengths(q_len, db_len, num_seqs)

    ratio = cpp_ss / bn_ss if bn_ss else 0.0

    table_rows.append({
        "name": q_name,
        "len": q_len,
        "bn_ladj": l_bn,
        "cpp_ladj": cpp_ladj,
        "bn_m_eff": bn_m_eff,
        "cpp_m_eff": cpp_m_eff,
        "bn_n_eff": bn_n_eff,
        "cpp_n_eff": cpp_n_eff,
        "bn_ss": bn_ss,
        "cpp_ss": cpp_ss,
        "ss_ratio": ratio
    })

print(f"{'Query ID':12s} | {'Len':4s} | {'BLAST+ L_adj':12s} {'cpp L_adj':10s} | {'BLAST+ m_eff':12s} {'cpp m_eff':10s} | {'BLAST+ n_eff':12s} {'cpp n_eff':10s} | {'BLAST+ ss':12s} {'cpp ss':10s} | {'ss Ratio':8s}")
print("-" * 130)
for r in table_rows:
    print(f"{r['name']:12s} | {r['len']:4d} | {r['bn_ladj']:12d} {r['cpp_ladj']:10.2f} | {r['bn_m_eff']:12d} {r['cpp_m_eff']:10.2f} | {r['bn_n_eff']:12d} {r['cpp_n_eff']:10.2f} | {r['bn_ss']:12d} {int(r['cpp_ss']):10d} | {r['ss_ratio']:8.4f}")
