import subprocess
import json
from pathlib import Path

frag_fasta = Path("data/sensitivity/frag_queries.fasta")
if not frag_fasta.exists():
    import sys
    sys.path.insert(0, "scripts")
    from run_blastn_on_frag import queries, frag_ids
    with open(frag_fasta, "w") as f:
        for qid in frag_ids:
            f.write(f">{qid}\n{queries[qid]}\n")

# Let's run blastcpp with --flank 1000 vs default 100 on the 6 fragmented queries
cmd_cpp_default = [
    "./build/blastcpp", "search",
    "--db", "data/sensitivity/synth_db_5mb.bidx",
    "--query", str(frag_fasta),
    "--outfmt", "6", "--dust", "false", "--strand", "both", "--evalue", "10",
    "-o", "data/sensitivity/frag_cpp_default.tsv"
]
subprocess.run(cmd_cpp_default, check=True)

# Run with --flank 1000
cmd_cpp_flank1000 = [
    "./build/blastcpp", "search",
    "--db", "data/sensitivity/synth_db_5mb.bidx",
    "--query", str(frag_fasta),
    "--outfmt", "6", "--dust", "false", "--strand", "both", "--evalue", "10",
    "--flank", "1000",
    "-o", "data/sensitivity/frag_cpp_flank1000.tsv"
]
subprocess.run(cmd_cpp_flank1000, check=True)

# Run with --flank 1000 and --bandwidth 64
cmd_cpp_flank_band = [
    "./build/blastcpp", "search",
    "--db", "data/sensitivity/synth_db_5mb.bidx",
    "--query", str(frag_fasta),
    "--outfmt", "6", "--dust", "false", "--strand", "both", "--evalue", "10",
    "--flank", "1000", "--bandwidth", "64",
    "-o", "data/sensitivity/frag_cpp_flank_band.tsv"
]
subprocess.run(cmd_cpp_flank_band, check=True)

def parse_top(tsv_path):
    top = {}
    with open(tsv_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split("\t")
            qid = p[0]
            if qid not in top:
                top[qid] = (int(p[3]), float(p[11]), int(p[6]), int(p[7]), int(p[8]), int(p[9]))
    return top

top_def = parse_top("data/sensitivity/frag_cpp_default.tsv")
top_f1000 = parse_top("data/sensitivity/frag_cpp_flank1000.tsv")
top_fb = parse_top("data/sensitivity/frag_cpp_flank_band.tsv")

print("=== Comparison of blastcpp on 6 fragmented queries ===")
for qid in [
    "sens_L300_ID80_R169_Minus",
    "sens_L1000_ID80_R015_Minus",
    "sens_L1000_ID80_R051_Minus",
    "sens_L1000_ID80_R075_Minus",
    "sens_L1000_ID80_R081_Minus",
    "sens_L1000_ID80_R115_Minus"
]:
    d = top_def.get(qid, (0, 0, 0, 0, 0, 0))
    f = top_f1000.get(qid, (0, 0, 0, 0, 0, 0))
    b = top_fb.get(qid, (0, 0, 0, 0, 0, 0))
    print(f"\n{qid}:")
    print(f"  Default (flank 100, band 32):  len={d[0]}, bits={d[1]:.1f}, Q={d[2]}..{d[3]}, S={d[4]}..{d[5]}")
    print(f"  Flank 1000, band 32:           len={f[0]}, bits={f[1]:.1f}, Q={f[2]}..{f[3]}, S={f[4]}..{f[5]}")
    print(f"  Flank 1000, band 64:           len={b[0]}, bits={b[1]:.1f}, Q={b[2]}..{b[3]}, S={b[4]}..{b[5]}")
