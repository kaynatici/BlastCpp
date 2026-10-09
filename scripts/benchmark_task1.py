import subprocess
import time
import os
import json

ROOT = "/root/projects/blastcpp"
BLASTCPP = f"{ROOT}/build-release/blastcpp"
MAKEBLASTDB = "/usr/bin/makeblastdb"
BLASTN = "/usr/bin/blastn"
DATA = f"{ROOT}/data"

DATABASES = [
    {
        "name": "lambda_phage",
        "fasta": f"{DATA}/lambda_phage.fasta",
        "blastcpp_idx": f"{DATA}/lambda_phage.bidx",
        "blast_prefix": f"{DATA}/lambda_phage",
        "query": f"{DATA}/queries/query1_lambda_500bp.fasta"
    },
    {
        "name": "ecoli_mg1655",
        "fasta": f"{DATA}/ecoli_mg1655.fasta",
        "blastcpp_idx": f"{DATA}/ecoli_mg1655.bidx",
        "blast_prefix": f"{DATA}/ecoli_mg1655",
        "query": f"{DATA}/queries/query2_ecoli_500bp.fasta"
    },
    {
        "name": "viruses",
        "fasta": f"{DATA}/viruses.fasta",
        "blastcpp_idx": f"{DATA}/viruses.bidx",
        "blast_prefix": f"{DATA}/viruses",
        "query": f"{DATA}/queries/query1_lambda_500bp.fasta"
    },
    {
        "name": "ref_viruses_rep_genomes",
        "fasta": f"{DATA}/ref_viruses_rep_genomes.fasta",
        "blastcpp_idx": f"{DATA}/ref_viruses_rep_genomes.bidx",
        "blast_prefix": "/root/blastdb/ref_viruses_rep_genomes",
        "query": f"{DATA}/queries/query1_lambda_500bp.fasta"
    }
]

def run_timed(cmd):
    full_cmd = ["/usr/bin/time", "-v"] + cmd
    start = time.perf_counter()
    proc = subprocess.run(full_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    elapsed = time.perf_counter() - start
    
    max_rss = 0
    for line in proc.stderr.splitlines():
        if "Maximum resident set size" in line:
            parts = line.split(":")
            if len(parts) >= 2:
                try:
                    max_rss = int(parts[-1].strip())
                except ValueError:
                    pass
            
    return {
        "returncode": proc.returncode,
        "elapsed": elapsed,
        "max_rss_kb": max_rss,
        "stdout": proc.stdout,
        "stderr": proc.stderr
    }

def get_blastdb_size(prefix):
    total = 0
    parent = os.path.dirname(prefix)
    base = os.path.basename(prefix)
    for fname in os.listdir(parent):
        if fname.startswith(base + ".n"):
            total += os.path.getsize(os.path.join(parent, fname))
    return total

def benchmark():
    results = {}
    for db in DATABASES:
        name = db["name"]
        print(f"=== Benchmarking {name} ===", flush=True)
        res = {"name": name}
        
        # 1. blastcpp makedb
        tmp_idx_prefix = f"/tmp/bench_{name}"
        tmp_idx_file = f"/tmp/bench_{name}.bidx"
        if os.path.exists(tmp_idx_file):
            os.remove(tmp_idx_file)
            
        print("  Running blastcpp makedb...", flush=True)
        mk_res = run_timed([BLASTCPP, "makedb", "--in", db["fasta"], "--out", tmp_idx_prefix])
        res["blastcpp_makedb_time_s"] = mk_res["elapsed"]
        res["blastcpp_makedb_rss_kb"] = mk_res["max_rss_kb"]
        res["blastcpp_idx_size_bytes"] = os.path.getsize(tmp_idx_file) if os.path.exists(tmp_idx_file) else os.path.getsize(db["blastcpp_idx"])
        if os.path.exists(tmp_idx_file):
            os.remove(tmp_idx_file)

        # 2. makeblastdb
        tmp_blast_prefix = f"/tmp/bench_blast_{name}"
        for f in os.listdir("/tmp"):
            if f.startswith(f"bench_blast_{name}.n"):
                try:
                    os.remove(f"/tmp/{f}")
                except OSError:
                    pass
                
        print("  Running makeblastdb...", flush=True)
        mb_res = run_timed([MAKEBLASTDB, "-in", db["fasta"], "-dbtype", "nucl", "-out", tmp_blast_prefix])
        res["blast_makedb_time_s"] = mb_res["elapsed"]
        res["blast_makedb_rss_kb"] = mb_res["max_rss_kb"]
        res["blast_idx_size_bytes"] = get_blastdb_size(tmp_blast_prefix)
        for f in os.listdir("/tmp"):
            if f.startswith(f"bench_blast_{name}.n"):
                try:
                    os.remove(f"/tmp/{f}")
                except OSError:
                    pass
                
        # 3. blastcpp search
        print("  Running blastcpp search...", flush=True)
        db_path = db["blastcpp_idx"][:-5] if db["blastcpp_idx"].endswith(".bidx") else db["blastcpp_idx"]
        srch_res = run_timed([
            BLASTCPP, "search",
            "--db", db_path,
            "--query", db["query"],
            "--reward", "2",
            "--penalty", "-3",
            "--gapopen", "5",
            "--gapextend", "2",
            "--dust", "yes",
            "--evalue", "10",
            "--word-size", "11",
            "--outfmt", "6"
        ])
        res["blastcpp_search_time_s"] = srch_res["elapsed"]
        res["blastcpp_search_rss_kb"] = srch_res["max_rss_kb"]
        
        # 4. BLAST+ blastn
        print("  Running BLAST+ blastn...", flush=True)
        b_res = run_timed([
            BLASTN,
            "-db", db["blast_prefix"],
            "-query", db["query"],
            "-task", "blastn",
            "-word_size", "11",
            "-reward", "2",
            "-penalty", "-3",
            "-gapopen", "5",
            "-gapextend", "2",
            "-dust", "yes",
            "-evalue", "10",
            "-num_threads", "1",
            "-outfmt", "6"
        ])
        res["blast_search_time_s"] = b_res["elapsed"]
        res["blast_search_rss_kb"] = b_res["max_rss_kb"]
        
        results[name] = res
        print(f"  blastcpp makedb: {res['blastcpp_makedb_time_s']:.3f} s, RSS {res['blastcpp_makedb_rss_kb']/1024:.1f} MB, Size {res['blastcpp_idx_size_bytes']/(1024*1024):.1f} MB", flush=True)
        print(f"  makeblastdb:     {res['blast_makedb_time_s']:.3f} s, RSS {res['blast_makedb_rss_kb']/1024:.1f} MB, Size {res['blast_idx_size_bytes']/(1024*1024):.1f} MB", flush=True)
        print(f"  blastcpp search: {res['blastcpp_search_time_s']:.3f} s, RSS {res['blastcpp_search_rss_kb']/1024:.1f} MB", flush=True)
        print(f"  BLAST+ search:   {res['blast_search_time_s']:.3f} s, RSS {res['blast_search_rss_kb']/1024:.1f} MB", flush=True)

    with open(f"{ROOT}/baseline_benchmarks_before.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nBenchmark saved to baseline_benchmarks_before.json", flush=True)

if __name__ == "__main__":
    benchmark()
