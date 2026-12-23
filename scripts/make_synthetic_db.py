#!/usr/bin/env python3
"""
scripts/make_synthetic_db.py
Generates synthetic nucleotide FASTA databases and ground-truth planted queries
for offline testing, validation, and benchmarking.
"""

import os
import sys
import json
import random
import subprocess
from pathlib import Path

# Fix random seed for exact reproducibility
random.seed(42)

BASES = ['A', 'C', 'G', 'T']

def generate_random_sequence(length: int, gc_content: float = 0.5) -> str:
    """Generates random DNA sequence with specified GC content."""
    at_weight = (1.0 - gc_content) / 2.0
    gc_weight = gc_content / 2.0
    weights = [at_weight, gc_weight, gc_weight, at_weight]
    return ''.join(random.choices(BASES, weights=weights, k=length))

def reverse_complement(seq: str) -> str:
    """Computes reverse complement of DNA sequence."""
    trans = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
    return seq.translate(trans)[::-1]

def mutate_sequence(seq: str, target_identity: float, indel_fraction: float = 0.10) -> str:
    """
    Mutates sequence to achieve target identity with ~indel_fraction indels.
    """
    seq_list = list(seq)
    total_mutations = int(round(len(seq) * (1.0 - target_identity)))
    num_indels = int(round(total_mutations * indel_fraction))
    num_subs = total_mutations - num_indels

    # 1. Substitutions
    sub_positions = random.sample(range(len(seq_list)), min(num_subs, len(seq_list)))
    for pos in sub_positions:
        orig_base = seq_list[pos]
        candidates = [b for b in BASES if b != orig_base]
        seq_list[pos] = random.choice(candidates)

    mutated_str = ''.join(seq_list)

    # 2. Indels (small 1-3 bp insertions/deletions)
    for _ in range(num_indels):
        if len(mutated_str) < 20:
            break
        indel_type = random.choice(['ins', 'del'])
        idx = random.randint(1, len(mutated_str) - 2)
        indel_len = random.randint(1, 3)
        if indel_type == 'del':
            mutated_str = mutated_str[:idx] + mutated_str[idx + indel_len:]
        else:
            ins_seq = ''.join(random.choices(BASES, k=indel_len))
            mutated_str = mutated_str[:idx] + ins_seq + mutated_str[idx:]

    return mutated_str

def write_fasta(filepath: Path, records: list[tuple[str, str, str]]):
    """Writes FASTA records (id, description, sequence) with 60-char line wrapping."""
    with open(filepath, 'w', encoding='utf-8') as f:
        for seq_id, desc, seq in records:
            header = f">{seq_id} {desc}".strip()
            f.write(header + '\n')
            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + '\n')

def main():
    root_dir = Path(__file__).resolve().parent.parent
    data_dir = root_dir / 'data'
    data_dir.mkdir(exist_ok=True)

    print("Generating synthetic benchmark datasets in data/...")

    # 1. Lambda Phage (~48,502 bp, GC ~49.9%)
    lambda_len = 48502
    lambda_seq = generate_random_sequence(lambda_len, gc_content=0.499)
    lambda_path = data_dir / 'lambda_phage.fasta'
    write_fasta(lambda_path, [('NC_001416.1', 'Enterobacteria phage lambda, complete genome (synthetic)', lambda_seq)])
    print(f"  - Created {lambda_path.name} ({lambda_len:,} bp)")

    # 2. E. coli K-12 MG1655 (~4,641,652 bp, GC ~50.8%)
    ecoli_len = 4641652
    ecoli_seq = generate_random_sequence(ecoli_len, gc_content=0.508)
    ecoli_path = data_dir / 'ecoli_mg1655.fasta'
    write_fasta(ecoli_path, [('NC_000913.3', 'Escherichia coli str. K-12 substr. MG1655, complete genome (synthetic)', ecoli_seq)])
    print(f"  - Created {ecoli_path.name} ({ecoli_len:,} bp)")

    # 3. Assorted Viruses (~50 genomes, 5 kb to 50 kb)
    virus_records = []
    total_virus_bp = 0
    for i in range(1, 51):
        v_len = random.randint(5000, 50000)
        v_gc = random.uniform(0.35, 0.65)
        v_seq = generate_random_sequence(v_len, gc_content=v_gc)
        v_id = f"VIRUS_{i:03d}"
        v_desc = f"Synthetic viral genome {i}, length {v_len} bp, GC {v_gc*100:.1f}%"
        virus_records.append((v_id, v_desc, v_seq))
        total_virus_bp += v_len

    viruses_path = data_dir / 'viruses.fasta'
    write_fasta(viruses_path, virus_records)
    print(f"  - Created {viruses_path.name} (50 sequences, {total_virus_bp:,} bp total)")

    # 4. Planted Ground Truth Queries (from Lambda Phage & E. coli)
    truth_records = []
    query_fasta_records = []

    # Plant 20 queries with various lengths (100 to 1000 bp), identities (80% to 100%), both strands
    targets = [
        ('NC_001416.1', lambda_seq),
        ('NC_000913.3', ecoli_seq)
    ]

    for q_idx in range(1, 21):
        target_id, target_seq = random.choice(targets)
        q_len = random.choice([150, 250, 400, 600, 800])
        identity = random.choice([0.80, 0.85, 0.90, 0.95, 0.98, 1.00])
        strand = random.choice(['Plus', 'Minus'])

        max_start = len(target_seq) - q_len - 100
        plant_start = random.randint(50, max_start)
        plant_end = plant_start + q_len
        original_subseq = target_seq[plant_start:plant_end]

        mutated = mutate_sequence(original_subseq, identity)
        if strand == 'Minus':
            query_seq = reverse_complement(mutated)
        else:
            query_seq = mutated

        q_id = f"planted_q{q_idx:02d}_{int(identity*100)}pct_{strand.lower()}"
        q_desc = f"Planted in {target_id} [{plant_start}..{plant_end}] target_identity={identity*100:.1f}% strand={strand}"

        query_fasta_records.append((q_id, q_desc, query_seq))
        truth_records.append({
            'query_id': q_id,
            'subject_id': target_id,
            'planted_start': plant_start + 1, # 1-based inclusive
            'planted_end': plant_end,
            'target_identity': identity,
            'strand': strand,
            'query_length': len(query_seq)
        })

    queries_path = data_dir / 'planted_queries.fasta'
    write_fasta(queries_path, query_fasta_records)
    print(f"  - Created {queries_path.name} ({len(query_fasta_records)} queries)")

    truth_path = data_dir / 'planted_truth.json'
    with open(truth_path, 'w', encoding='utf-8') as f:
        json.dump(truth_records, f, indent=2)
    print(f"  - Saved truth annotations to {truth_path.name}")

    # 5. Build WordIndex database files using blastcpp makedb
    blastcpp_bin = root_dir / 'build' / 'blastcpp'
    if blastcpp_bin.exists():
        print("\nBuilding blastcpp database indexes (.bidx)...")
        for fasta_file in [lambda_path, ecoli_path, viruses_path]:
            prefix = fasta_file.with_suffix('')
            cmd = [str(blastcpp_bin), 'makedb', '--in', str(fasta_file), '--out', str(prefix), '--word-size', '11']
            print(f"  Running: {' '.join(cmd)}")
            subprocess.run(cmd, check=True)

    print("\nSynthetic data generation completed successfully.")

if __name__ == '__main__':
    main()
