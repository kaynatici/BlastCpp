#!/usr/bin/env python3
import subprocess
import tempfile
from pathlib import Path

def test_query_len(q_len, db_fasta):
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        db_prefix = str(tmp / "db")
        subprocess.run(["makeblastdb", "-in", str(db_fasta), "-dbtype", "nucl", "-out", db_prefix],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

        q_path = tmp / "q.fasta"
        # Generate dummy query of length q_len
        seq = "A" * (q_len // 4) + "C" * (q_len // 4) + "G" * (q_len // 4) + "T" * (q_len - 3 * (q_len // 4))
        with open(q_path, "w") as f:
            f.write(f">q{q_len}\n{seq}\n")

        res = subprocess.run([
            "blastn", "-db", db_prefix, "-query", str(q_path),
            "-task", "blastn", "-word_size", "11", "-reward", "2", "-penalty", "-3",
            "-gapopen", "5", "-gapextend", "2", "-dust", "no", "-evalue", "10",
            "-strand", "plus", "-outfmt", "0"
        ], capture_output=True, text=True, check=True)

        # Parse stats
        lines = res.stdout.splitlines()
        eff_space = None
        db_letters = None
        db_seqs = None
        for line in lines:
            if "Effective search space used:" in line:
                eff_space = int(line.split(":")[-1].strip())
            elif "Number of letters in database:" in line:
                db_letters = int(line.split(":")[-1].strip().replace(",", ""))
            elif "Number of sequences in database:" in line:
                db_seqs = int(line.split(":")[-1].strip().replace(",", ""))

        # blastcpp calculation
        import math
        K = 0.410
        H = 0.780
        l = 0.0
        for _ in range(30):
            m_p = max(1.0, q_len - l)
            n_p = max(1.0, db_letters - db_seqs * l)
            ss = K * m_p * n_p
            l_next = math.log(max(1.0, ss)) / H
            if abs(l_next - l) < 1e-6:
                l = l_next
                break
            l = l_next
        m_eff = max(1.0, q_len - l)
        n_eff = max(1.0, db_letters - db_seqs * l)
        blastcpp_ss = m_eff * n_eff

        ratio = blastcpp_ss / eff_space if eff_space else 1.0
        print(f"Query len={q_len:4d}: blastn_space={eff_space:10d}, blastcpp_space={int(blastcpp_ss):10d}, ratio={ratio:.4f}, blastcpp_l={l:.2f}")

if __name__ == "__main__":
    db_fasta = Path("/root/projects/blastcpp/data/lambda_phage.fasta")
    for ql in [50, 100, 200, 300, 500, 1000]:
        test_query_len(ql, db_fasta)
