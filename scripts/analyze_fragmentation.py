import json
import subprocess
from pathlib import Path
from scripts.sensitivity_experiment import (
    generate_random_db,
    generate_planted_queries
)

def main():
    exp_dir = Path("/tmp/frag_eval")
    exp_dir.mkdir(parents=True, exist_ok=True)

    db_fasta = exp_dir / "synth_db.fasta"
    query_fasta = exp_dir / "planted_queries.fasta"
    truth_json = exp_dir / "truth.json"

    print("1. Generating 5 Mb DB...")
    db_seq = generate_random_db(db_fasta, length=5_000_000, seed=42)

    print("2. Indexing DB...")
    db_cpp = exp_dir / "db_cpp"
    if not Path(str(db_cpp) + ".bidx").exists():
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

    target_qids = [
        "sens_L300_ID80_R169_Minus",
        "sens_L1000_ID80_R015_Minus",
        "sens_L1000_ID80_R051_Minus",
        "sens_L1000_ID80_R075_Minus",
        "sens_L1000_ID80_R081_Minus",
        "sens_L1000_ID80_R115_Minus"
    ]

    # Write target queries to a small fasta
    target_fasta = exp_dir / "targets.fasta"
    target_seqs = {}
    with open(query_fasta) as f:
        cid = None
        cseq = []
        for l in f:
            l = l.strip()
            if l.startswith(">"):
                if cid in target_qids:
                    target_seqs[cid] = "".join(cseq)
                cid = l[1:]
                cseq = []
            else:
                cseq.append(l)
        if cid in target_qids:
            target_seqs[cid] = "".join(cseq)

    with open(target_fasta, "w") as f:
        for qid in target_qids:
            f.write(f">{qid}\n{target_seqs[qid]}\n")

    print("4. Running search on target queries...")
    out_blastcpp = exp_dir / "res_targets.tsv"
    subprocess.run([
        "./build/blastcpp", "search", "--db", str(db_cpp), "--query", str(target_fasta),
        "--outfmt", "6", "--evalue", "10", "--dust", "false", "--strand", "both",
        "--out", str(out_blastcpp)
    ], check=True)

    all_hsps = {}
    with open(out_blastcpp) as f:
        for line in f:
            p = line.strip().split("\t")
            if not p or p[0] not in target_qids:
                continue
            qid = p[0]
            sstart, send = int(p[8]), int(p[9])
            qstart, qend = int(p[6]), int(p[7])
            strand = "Plus" if sstart <= send else "Minus"
            h = {
                "qstart": qstart,
                "qend": qend,
                "sstart": sstart,
                "send": send,
                "smin": min(sstart, send),
                "smax": max(sstart, send),
                "strand": strand,
                "bitscore": float(p[11]),
                "pident": float(p[2]),
                "length": int(p[3]),
                "gaps": int(p[5]),
                "evalue": float(p[10])
            }
            if qid not in all_hsps:
                all_hsps[qid] = []
            all_hsps[qid].append(h)

    print("\n" + "=" * 80)
    print("DETAILED FRAGMENTATION & JUNCTION ANALYSIS")
    print("=" * 80)

    for qid in target_qids:
        t = truth_map[qid]
        hsps = all_hsps.get(qid, [])
        # Filter to homologous region on correct strand
        homolog_hsps = [h for h in hsps if h["strand"] == t["strand"] and max(0, min(h["smax"], t["send"]) - max(h["smin"], t["sstart"]) + 1) > 20]
        # Sort by qstart
        homolog_hsps.sort(key=lambda h: h["qstart"])

        print(f"\n>>> Replicate: {qid}")
        print(f"    Truth locus: Sbjct {t['sstart']}..{t['send']} (len {t['target_length']} bp), Strand {t['strand']}")
        print(f"    Total homologous HSPs: {len(homolog_hsps)}")

        for i, h in enumerate(homolog_hsps):
            # In Minus strand, subject coordinates decrease as query coordinates increase:
            # diagonal in (query, subject) space can be defined as d = sstart + qstart
            # Or in forward strand coordinates: d = subject_forward_start - query_start
            # In blastcpp, for minus strand: subject is reverse complemented or searched reverse.
            # In 1-based coordinates: sstart > send. As query advances by delta, subject decreases by delta.
            # Constant sum: S_diag = sstart + qstart = send + qend (in ungapped alignment)
            s_diag = h["sstart"] + h["qstart"]
            overlap = max(0, min(h["smax"], t["send"]) - max(h["smin"], t["sstart"]) + 1)
            print(f"      HSP {i+1}: Query [{h['qstart']:4d}..{h['qend']:4d}] (span {h['qend']-h['qstart']+1:3d} bp) | Sbjct [{h['sstart']:7d}..{h['send']:7d}] (span {abs(h['send']-h['sstart'])+1:3d} bp) | Overlap {overlap:3d} bp ({overlap/t['target_length']:.1%}) | Bits {h['bitscore']:5.1f} | S_diag {s_diag}")

        for i in range(len(homolog_hsps) - 1):
            h1 = homolog_hsps[i]
            h2 = homolog_hsps[i+1]
            q_gap = h2["qstart"] - h1["qend"] - 1
            # In Minus strand: h1 ends at h1['send'], h2 starts at h2['sstart']. Gap between them:
            s_gap = h1["send"] - h2["sstart"] - 1
            diag1 = h1["sstart"] + h1["qstart"]
            diag2 = h2["sstart"] + h2["qstart"]
            delta_diag = diag2 - diag1

            # Check intervening sequence in query and subject
            q_inter = target_seqs[qid][h1["qend"]:h2["qstart"]-1] if q_gap > 0 else ""
            print(f"      --> Junction {i+1}-{i+2}:")
            print(f"          Query gap:   {q_gap} bp (intervening: {q_gap} bases)")
            print(f"          Subject gap: {s_gap} bp")
            print(f"          Diagonal shift (Delta diag): {delta_diag} bp (band W=32 limit)")

if __name__ == "__main__":
    main()
