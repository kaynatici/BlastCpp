import subprocess
import random
import math
from pathlib import Path

# Generate 1 Mb DB (seed=777)
print("Generating 1 Mb random database (seed=777)...")
rng_db = random.Random(777)
bases = ['A', 'C', 'G', 'T']
db_len = 1_000_000
db_seq = "".join(rng_db.choice(bases) for _ in range(db_len))

db_fasta = Path("/tmp/calib_1mb.fasta")
with open(db_fasta, "w") as f:
    f.write(f">calib_db_1mb Synthetic 1Mb GC50%\n{db_seq}\n")

# Build BLAST+ db
subprocess.run(["makeblastdb", "-in", str(db_fasta), "-dbtype", "nucl", "-out", "/tmp/calib_db_blastn"], check=True)

# Generate 1,000 random queries (lengths 100..500 bp, seed=888)
n_queries = 1000
rng_q = random.Random(888)
q_fasta = Path("/tmp/calib_q1000.fasta")
with open(q_fasta, "w") as f:
    for i in range(n_queries):
        q_len = rng_q.randint(100, 500)
        q_s = "".join(rng_q.choice(bases) for _ in range(q_len))
        f.write(f">q_{i:04d}_len{q_len}\n{q_s}\n")

thresholds = [10.0, 1.0, 0.1, 0.01]

def run_experiment(tool: str, k: int):
    print(f"\n--- Running {tool} with word size k={k} ---")
    if tool == "blastcpp":
        bidx_path = Path(f"/tmp/calib_1mb_k{k}.bidx")
        subprocess.run(["./build/blastcpp", "makedb", "-i", str(db_fasta), "-o", str(bidx_path), "-k", str(k)], check=True)
        out_tsv = Path(f"/tmp/out_cpp_k{k}.tsv")
        subprocess.run([
            "./build/blastcpp", "search", "--db", str(bidx_path), "--query", str(q_fasta),
            "--outfmt", "6", "--dust", "no", "--word-size", str(k),
            "--reward", "2", "--penalty", "-3", "--gapopen", "5", "--gapextend", "2",
            "--evalue", "10.0", "-o", str(out_tsv)
        ], check=True)
    else:
        out_tsv = Path(f"/tmp/out_bn_k{k}.tsv")
        subprocess.run([
            "blastn", "-db", "/tmp/calib_db_blastn", "-query", str(q_fasta),
            "-task", "blastn", "-word_size", str(k), "-reward", "2", "-penalty", "-3",
            "-gapopen", "5", "-gapextend", "2", "-dust", "no", "-strand", "both",
            "-evalue", "10.0", "-outfmt", "6", "-out", str(out_tsv)
        ], check=True)

    # Parse evalues
    evals = []
    with open(out_tsv, "r") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) >= 11:
                try:
                    evals.append(float(parts[10]))
                except ValueError:
                    pass

    print(f"Results for {tool} (k={k}): Total records = {len(evals)}")
    res = {}
    for thr in thresholds:
        cnt = sum(1 for e in evals if e <= thr)
        rate = cnt / n_queries
        ratio = rate / thr
        margin = 1.96 * math.sqrt(cnt) / n_queries
        print(f"  E <= {thr:5.2f}: count = {cnt:5d} | rate = {rate:.4f} [+/- {margin:.4f}] | ratio (obs/exp) = {ratio:.3f}")
        res[thr] = (cnt, rate, ratio)
    return res

# Run blastcpp at k=11, k=8, k=7
res_cpp_11 = run_experiment("blastcpp", 11)
res_cpp_8  = run_experiment("blastcpp", 8)
res_cpp_7  = run_experiment("blastcpp", 7)

# Run BLAST+ at k=11, k=8, k=7
res_bn_11  = run_experiment("blastn", 11)
res_bn_8   = run_experiment("blastn", 8)
res_bn_7   = run_experiment("blastn", 7)
