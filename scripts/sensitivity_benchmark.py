#!/usr/bin/env python3
"""
scripts/sensitivity_benchmark.py
Benchmarks search sensitivity, runtime per query, and peak memory across
various sequence identity levels (80%, 90%, 95%, 99%) with 200 replicates each.
"""

import os
import sys
import time
import json
import random
import shutil
import resource
import subprocess
from pathlib import Path

random.seed(1337)
BASES = ['A', 'C', 'G', 'T']

def mutate_sequence(seq: str, target_identity: float, indel_fraction: float = 0.10) -> str:
    """Mutates sequence to achieve target identity with substitutions and indels."""
    seq_list = list(seq)
    total_mutations = int(round(len(seq) * (1.0 - target_identity)))
    num_indels = int(round(total_mutations * indel_fraction))
    num_subs = total_mutations - num_indels

    # Substitutions
    sub_positions = random.sample(range(len(seq_list)), min(num_subs, len(seq_list)))
    for pos in sub_positions:
        orig = seq_list[pos]
        candidates = [b for b in BASES if b != orig]
        seq_list[pos] = random.choice(candidates)

    mutated = ''.join(seq_list)

    # Indels
    for _ in range(num_indels):
        if len(mutated) < 20:
            break
        indel_type = random.choice(['ins', 'del'])
        idx = random.randint(1, len(mutated) - 2)
        indel_len = random.randint(1, 2)
        if indel_type == 'del':
            mutated = mutated[:idx] + mutated[idx + indel_len:]
        else:
            ins_seq = ''.join(random.choices(BASES, k=indel_len))
            mutated = mutated[:idx] + ins_seq + mutated[idx:]

    return mutated

def parse_outfmt6_best_hits(tsv_path: Path) -> dict[str, dict]:
    """Parses outfmt 6 TSV and returns best hit per query."""
    best_hits = {}
    if not tsv_path.exists():
        return best_hits

    with open(tsv_path, 'r', encoding='utf-8') as f:
        for line in f:
            if not line or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 12:
                continue
            qid = parts[0]
            if qid in best_hits:
                continue
            try:
                best_hits[qid] = {
                    'sseqid': parts[1],
                    'pident': float(parts[2]),
                    'length': int(parts[3]),
                    'qstart': int(parts[6]),
                    'qend': int(parts[7]),
                    'sstart': int(parts[8]),
                    'send': int(parts[9]),
                    'evalue': float(parts[10]),
                    'bitscore': float(parts[11])
                }
            except ValueError:
                continue
    return best_hits

def run_benchmark():
    root_dir = Path(__file__).resolve().parent.parent
    data_dir = root_dir / 'data'
    build_dir = root_dir / 'build'
    bench_dir = Path("/tmp/blastcpp_bench")
    bench_dir.mkdir(parents=True, exist_ok=True)

    blastcpp_bin = build_dir / 'blastcpp'
    if not blastcpp_bin.exists():
        print(f"Error: {blastcpp_bin} not found. Please build the project.")
        sys.exit(1)

    print("==========================================================")
    print("  blastcpp Sensitivity & Runtime Benchmark")
    print("==========================================================")

    # 1. Prepare target genome (Lambda Phage or E. coli)
    lambda_fasta = data_dir / 'lambda_phage.fasta'
    if not lambda_fasta.exists():
        make_db_script = root_dir / 'scripts' / 'make_synthetic_db.py'
        subprocess.run([sys.executable, str(make_db_script)], check=True)

    # Read genome sequence
    genome_seq = ""
    genome_id = ""
    with open(lambda_fasta, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                genome_id = line[1:].split()[0]
            else:
                genome_seq += line

    genome_len = len(genome_seq)
    print(f"Target Database: {genome_id} ({genome_len:,} bp)")

    # Ensure blastcpp index exists
    blastcpp_db = str(data_dir / 'lambda_phage')
    if not (data_dir / 'lambda_phage.bidx').exists():
        subprocess.run([str(blastcpp_bin), 'makedb', '--in', str(lambda_fasta), '--out', blastcpp_db, '--word-size', '11'], check=True)

    # Check NCBI blastn availability for comparison
    has_blastn = shutil.which('blastn') is not None and shutil.which('makeblastdb') is not None
    blastn_db = str(bench_dir / 'lambda_blastn')
    if has_blastn:
        tmp_lambda_fasta = bench_dir / 'lambda_phage.fasta'
        shutil.copy2(lambda_fasta, tmp_lambda_fasta)
        subprocess.run(['makeblastdb', '-in', str(tmp_lambda_fasta), '-dbtype', 'nucl', '-out', blastn_db], check=True, stdout=subprocess.DEVNULL)

    # 2. Generate Simulated Queries
    identities = [0.80, 0.90, 0.95, 0.99]
    num_replicates = 200
    query_length = 300
    tolerance = 25 # coordinate tolerance in bp

    benchmark_results = []

    print(f"\nSimulating {len(identities)} identity levels x {num_replicates} replicates = {len(identities)*num_replicates} total queries...")
    print(f"Query Length: {query_length} bp | Coordinate Tolerance: ±{tolerance} bp\n")

    for id_val in identities:
        pct_label = int(round(id_val * 100))
        query_fasta = bench_dir / f"queries_{pct_label}pct.fasta"
        truth_list = []

        with open(query_fasta, 'w', encoding='utf-8') as qf:
            for rep in range(1, num_replicates + 1):
                qid = f"sim_{pct_label}pct_rep{rep:03d}"
                start_pos = random.randint(10, genome_len - query_length - 50)
                end_pos = start_pos + query_length
                subseq = genome_seq[start_pos:end_pos]
                mutated = mutate_sequence(subseq, id_val)

                qf.write(f">{qid}\n{mutated}\n")
                truth_list.append({
                    'qid': qid,
                    'start': start_pos + 1,
                    'end': end_pos
                })

        # Run blastcpp
        out_blastcpp = bench_dir / f"res_blastcpp_{pct_label}pct.tsv"
        t0 = time.perf_counter()
        cmd_cpp = [
            str(blastcpp_bin), 'search',
            '--db', blastcpp_db,
            '--query', str(query_fasta),
            '--outfmt', '6',
            '--evalue', '10',
            '--dust', 'false',
            '--strand', 'plus',
            '--out', str(out_blastcpp)
        ]
        res_usage_start = resource.getrusage(resource.RUSAGE_CHILDREN)
        subprocess.run(cmd_cpp, check=True)
        res_usage_end = resource.getrusage(resource.RUSAGE_CHILDREN)
        t1 = time.perf_counter()

        elapsed_cpp = (t1 - t0)
        ms_per_query_cpp = (elapsed_cpp / num_replicates) * 1000.0

        hits_cpp = parse_outfmt6_best_hits(out_blastcpp)

        # Evaluate sensitivity
        correct_cpp = 0
        for item in truth_list:
            qid = item['qid']
            if qid in hits_cpp:
                hit = hits_cpp[qid]
                s_min = min(hit['sstart'], hit['send'])
                s_max = max(hit['sstart'], hit['send'])
                if abs(s_min - item['start']) <= tolerance and abs(s_max - item['end']) <= tolerance:
                    correct_cpp += 1

        sens_cpp = (correct_cpp / num_replicates) * 100.0

        # Run blastn if available
        sens_blastn = 0.0
        ms_per_query_blastn = 0.0
        if has_blastn:
            out_blastn = bench_dir / f"res_blastn_{pct_label}pct.tsv"
            t0_n = time.perf_counter()
            cmd_n = [
                'blastn',
                '-db', blastn_db,
                '-query', str(query_fasta),
                '-task', 'blastn',
                '-word_size', '11',
                '-reward', '2',
                '-penalty', '-3',
                '-gapopen', '5',
                '-gapextend', '2',
                '-dust', 'no',
                '-strand', 'plus',
                '-outfmt', '6',
                '-evalue', '10',
                '-out', str(out_blastn)
            ]
            subprocess.run(cmd_n, check=True)
            t1_n = time.perf_counter()
            elapsed_n = (t1_n - t0_n)
            ms_per_query_blastn = (elapsed_n / num_replicates) * 1000.0

            hits_n = parse_outfmt6_best_hits(out_blastn)
            correct_n = 0
            for item in truth_list:
                qid = item['qid']
                if qid in hits_n:
                    hit = hits_n[qid]
                    s_min = min(hit['sstart'], hit['send'])
                    s_max = max(hit['sstart'], hit['send'])
                    if abs(s_min - item['start']) <= tolerance and abs(s_max - item['end']) <= tolerance:
                        correct_n += 1
            sens_blastn = (correct_n / num_replicates) * 100.0

        benchmark_results.append({
            'identity': pct_label,
            'replicates': num_replicates,
            'sens_cpp': sens_cpp,
            'sens_blastn': sens_blastn,
            'time_cpp_ms': ms_per_query_cpp,
            'time_blastn_ms': ms_per_query_blastn
        })

        print(f"  [{pct_label}% Identity] blastcpp Sensitivity: {sens_cpp:5.1f}% ({correct_cpp}/{num_replicates}) | Time: {ms_per_query_cpp:.2f} ms/query"
              + (f" | NCBI blastn Sens: {sens_blastn:5.1f}% ({ms_per_query_blastn:.2f} ms/query)" if has_blastn else ""))

    # Measure peak memory
    peak_kb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    # On Linux ru_maxrss is in kilobytes
    peak_mb = peak_kb / 1024.0 if sys.platform.startswith('linux') else peak_kb / (1024.0 * 1024.0)

    print(f"\nPeak Memory (ru_maxrss): {peak_mb:.2f} MB")
    print("\nBenchmark Summary Table:")
    print("-" * 75)
    print(f"{'Identity':<10} | {'Replicates':<10} | {'blastcpp Sens':<14} | {'blastn Sens':<14} | {'blastcpp (ms/q)':<16}")
    print("-" * 75)
    for r in benchmark_results:
        print(f"{r['identity']}%{'':<7} | {r['replicates']:<10} | {r['sens_cpp']:<13.1f}% | {r['sens_blastn']:<13.1f}% | {r['time_cpp_ms']:<16.2f}")
    print("-" * 75)

    shutil.rmtree(bench_dir, ignore_errors=True)

if __name__ == '__main__':
    run_benchmark()
