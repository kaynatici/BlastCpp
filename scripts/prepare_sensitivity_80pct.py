import json
import random
import subprocess
from pathlib import Path

data_dir = Path("data/sensitivity")
data_dir.mkdir(parents=True, exist_ok=True)

db_fasta = data_dir / "synth_db_5mb.fasta"
query_fasta = data_dir / "queries_80pct.fasta"

# 1. DB (seed=42)
if not db_fasta.exists():
    print("Generating 5 Mb DB...")
    rng = random.Random(42)
    bases = ['A', 'C', 'G', 'T']
    db_len = 5_000_000
    chunk_size = 100_000
    with open(db_fasta, "w") as f:
        f.write(">synth_db_5mb Synthetic Random Genome 5Mb GC50%\n")
        for _ in range(db_len // chunk_size):
            f.write("".join(rng.choice(bases) for _ in range(chunk_size)) + "\n")

# Read DB
with open(db_fasta) as f:
    db_seq = "".join(l.strip() for l in f if not l.startswith(">"))

def reverse_complement(seq):
    comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
    return "".join(comp.get(b, 'N') for b in reversed(seq))

# 2. Queries (seed=12345)
# Note: In generate_planted_queries, lengths=[100, 300, 1000], identities=[0.80, 0.90, 0.95, 0.99]
# To match exact random sequence state, we must run the RNG through the exact loop
rng_q = random.Random(12345)
bases = ['A', 'C', 'G', 'T']
reps_per_cell = 200

queries_80 = []
all_queries = {}

for q_len in [100, 300, 1000]:
    for ident in [0.80, 0.90, 0.95, 0.99]:
        ident_pct = int(round(ident * 100))
        for rep in range(reps_per_cell):
            strand = "Plus" if (rep % 2 == 0) else "Minus"
            qid = f"sens_L{q_len}_ID{ident_pct}_R{rep:03d}_{strand}"

            s_start = rng_q.randint(0, len(db_seq) - q_len - 100)
            s_orig = db_seq[s_start : s_start + q_len]

            total_muts = int(round(q_len * (1.0 - ident)))
            num_indels = int(round(0.10 * total_muts))
            num_subs = total_muts - num_indels

            indel_positions = sorted(rng_q.sample(range(10, q_len - 10), min(num_indels, q_len - 20)))
            q_parts = []
            s_idx = 0
            indel_ptr = 0

            while s_idx < q_len:
                if indel_ptr < len(indel_positions) and s_idx == indel_positions[indel_ptr]:
                    indel_ptr += 1
                    is_ins = (rng_q.random() < 0.5)
                    if is_ins:
                        q_parts.append(rng_q.choice(bases))
                        q_parts.append(s_orig[s_idx])
                        s_idx += 1
                    else:
                        s_idx += 1
                else:
                    q_parts.append(s_orig[s_idx])
                    s_idx += 1

            mut_seq = list("".join(q_parts))
            sub_cand_indices = list(range(len(mut_seq)))
            rng_q.shuffle(sub_cand_indices)
            applied_subs = 0
            for idx in sub_cand_indices:
                if applied_subs >= num_subs:
                    break
                orig_b = mut_seq[idx]
                alts = [b for b in bases if b != orig_b]
                mut_seq[idx] = rng_q.choice(alts)
                applied_subs += 1

            final_seq = "".join(mut_seq)
            if strand == "Minus":
                final_seq = reverse_complement(final_seq)

            all_queries[qid] = final_seq
            if abs(ident - 0.80) < 1e-4:
                queries_80.append((qid, final_seq, q_len))

print(f"Total 80% queries generated: {len(queries_80)}")
with open(query_fasta, "w") as f:
    for qid, qseq, _ in queries_80:
        f.write(f">{qid}\n{qseq}\n")

# Build bidx and blastdb if needed
bidx_file = data_dir / "synth_db_5mb.bidx"
if not bidx_file.exists():
    print("Building blastcpp index...")
    subprocess.run(["./build/blastcpp", "makedb", "-i", str(db_fasta), "-o", str(bidx_file), "-k", "11"], check=True)

blastdb_file = data_dir / "synth_db_5mb_blastn"
if not (data_dir / "synth_db_5mb_blastn.nhr").exists():
    print("Building blastn db...")
    subprocess.run(["makeblastdb", "-in", str(db_fasta), "-dbtype", "nucl", "-out", str(blastdb_file)], check=True)

print("Ready.")
