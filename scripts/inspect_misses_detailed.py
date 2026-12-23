import json
import math
import random
import subprocess
import time
from pathlib import Path
from scripts.sensitivity_experiment import (
    generate_random_db,
    generate_planted_queries,
    parse_outfmt6_top_hits,
    reverse_complement
)

def longest_exact_match(seq1: str, seq2: str) -> int:
    """Returns the length of the longest contiguous exact match between seq1 and seq2 (forward and revcomp)."""
    comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
    seq1_rc = "".join(comp.get(b, 'N') for b in reversed(seq1))

    def max_common(s1, s2):
        prev = [0] * (len(s2) + 1)
        m = 0
        for i in range(1, len(s1) + 1):
            curr = [0] * (len(s2) + 1)
            b1 = s1[i-1]
            for j in range(1, len(s2) + 1):
                if b1 == s2[j-1]:
                    v = prev[j-1] + 1
                    curr[j] = v
                    if v > m:
                        m = v
                else:
                    curr[j] = 0
            prev = curr
        return m

    return max(max_common(seq1, seq2), max_common(seq1_rc, seq2))

def main():
    exp_dir = Path("/tmp/detailed_miss_analysis")
    exp_dir.mkdir(parents=True, exist_ok=True)

    db_fasta = exp_dir / "synth_db.fasta"
    query_fasta = exp_dir / "planted_queries.fasta"
    truth_json = exp_dir / "truth.json"

    print("1. Generating 5 Mb DB...")
    db_seq = generate_random_db(db_fasta, length=5_000_000, seed=42)

    print("2. Indexing DB...")
    db_blastn = exp_dir / "db_blastn"
    subprocess.run(["makeblastdb", "-in", str(db_fasta), "-dbtype", "nucl", "-out", str(db_blastn)],
                   check=True, stdout=subprocess.DEVNULL)
    
    db_cpp = exp_dir / "db_cpp"
    subprocess.run(["./build/blastcpp", "makedb", "--in", str(db_fasta), "--out", str(db_cpp), "--word-size", "11"],
                   check=True, stdout=subprocess.DEVNULL)

    print("3. Generating planted queries...")
    lengths = [100, 300, 1000]
    identities = [0.80, 0.90, 0.95, 0.99]
    truth_records = generate_planted_queries(
        db_seq, query_fasta, truth_json,
        lengths=lengths, identities=identities, replicates_per_cell=200, seed=12345
    )
    truth_map = {t["query_id"]: t for t in truth_records}

    # Load query sequences
    query_seqs = {}
    with open(query_fasta, "r") as f:
        curr_id = None
        curr_seq = []
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if curr_id:
                    query_seqs[curr_id] = "".join(curr_seq)
                curr_id = line[1:]
                curr_seq = []
            else:
                curr_seq.append(line)
        if curr_id:
            query_seqs[curr_id] = "".join(curr_seq)

    print("4. Running searches...")
    out_blastcpp = exp_dir / "res_blastcpp.tsv"
    subprocess.run([
        "./build/blastcpp", "search", "--db", str(db_cpp), "--query", str(query_fasta),
        "--outfmt", "6", "--evalue", "10", "--dust", "false", "--strand", "both",
        "--out", str(out_blastcpp)
    ], check=True)

    out_blastn = exp_dir / "res_blastn.tsv"
    subprocess.run([
        "blastn", "-db", str(db_blastn), "-query", str(query_fasta),
        "-task", "blastn", "-word_size", "11", "-reward", "2", "-penalty", "-3",
        "-gapopen", "5", "-gapextend", "2", "-dust", "no", "-evalue", "10",
        "-strand", "both", "-outfmt", "6", "-out", str(out_blastn)
    ], check=True)

    top_cpp = parse_outfmt6_top_hits(out_blastcpp)
    top_bn = parse_outfmt6_top_hits(out_blastn)

    # Let's inspect all cells
    print("\n================ INSPECTION OF MISSES ================")
    for q_len in [100, 300, 1000]:
        for ident in [0.80, 0.90, 0.95, 0.99]:
            cell_truth = [t for t in truth_records if t["target_length"] == q_len and abs(t["target_identity"] - ident) < 1e-4]
            misses_cpp = []
            misses_bn = []

            for t in cell_truth:
                qid = t["query_id"]
                # cpp check
                cpp_ok = False
                if qid in top_cpp:
                    h = top_cpp[qid]
                    if h["strand"] == t["strand"]:
                        inter_len = max(0, min(h["smax"], t["send"]) - max(h["smin"], t["sstart"]) + 1)
                        if inter_len / float(t["target_length"]) >= 0.50:
                            cpp_ok = True
                if not cpp_ok:
                    misses_cpp.append(qid)

                # bn check
                bn_ok = False
                if qid in top_bn:
                    h = top_bn[qid]
                    if h["strand"] == t["strand"]:
                        inter_len = max(0, min(h["smax"], t["send"]) - max(h["smin"], t["sstart"]) + 1)
                        if inter_len / float(t["target_length"]) >= 0.50:
                            bn_ok = True
                if not bn_ok:
                    misses_bn.append(qid)

            if misses_cpp or misses_bn:
                print(f"\n--- Cell L={q_len} bp, ID={ident*100:.0f}%: blastcpp missed {len(misses_cpp)}, BLAST+ missed {len(misses_bn)} ---")
                print(f"blastcpp misses: {misses_cpp}")
                print(f"BLAST+ misses:   {misses_bn}")

                for qid in misses_cpp:
                    t = truth_map[qid]
                    qseq = query_seqs[qid]
                    # subject region in db
                    s_orig = db_seq[t["sstart"] - 1 : t["send"]]
                    lem = longest_exact_match(qseq, s_orig)
                    
                    cpp_hit = top_cpp.get(qid)
                    bn_hit = top_bn.get(qid)
                    print(f"\n  Query: {qid}")
                    print(f"    Truth: sstart={t['sstart']}, send={t['send']}, strand={t['strand']}, len={t['target_length']}")
                    print(f"    Longest exact match between query and planted copy: {lem} bp")
                    
                    if cpp_hit:
                        inter = max(0, min(cpp_hit["smax"], t["send"]) - max(cpp_hit["smin"], t["sstart"]) + 1)
                        print(f"    blastcpp top hit: {cpp_hit['smin']}..{cpp_hit['smax']} ({cpp_hit['strand']}), overlap={inter} bp ({inter/t['target_length']:.1%}), bits={cpp_hit['bitscore']}")
                    else:
                        print(f"    blastcpp top hit: NONE (no hit found)")

                    if bn_hit:
                        inter_bn = max(0, min(bn_hit["smax"], t["send"]) - max(bn_hit["smin"], t["sstart"]) + 1)
                        print(f"    BLAST+ top hit:   {bn_hit['smin']}..{bn_hit['smax']} ({bn_hit['strand']}), overlap={inter_bn} bp ({inter_bn/t['target_length']:.1%}), bits={bn_hit['bitscore']}")
                    else:
                        print(f"    BLAST+ top hit:   NONE")

                    # Check all blastcpp HSPs for this query in out_blastcpp
                    all_cpp_hsps = []
                    with open(out_blastcpp) as f:
                        for l in f:
                            p = l.strip().split("\t")
                            if p and p[0] == qid:
                                all_cpp_hsps.append(p)
                    if len(all_cpp_hsps) > 1:
                        print(f"    All blastcpp HSPs ({len(all_cpp_hsps)} total):")
                        for p in all_cpp_hsps:
                            s1, s2 = int(p[8]), int(p[9])
                            sm, sx = min(s1, s2), max(s1, s2)
                            ov = max(0, min(sx, t['send']) - max(sm, t['sstart']) + 1)
                            print(f"      HSP: {sm}..{sx} (strand {'Plus' if s1<=s2 else 'Minus'}), overlap={ov} ({ov/t['target_length']:.1%}), bits={p[11]}, eval={p[10]}")

if __name__ == "__main__":
    main()
