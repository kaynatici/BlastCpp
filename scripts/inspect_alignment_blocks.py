import subprocess
from pathlib import Path

with open("data/planted_queries.fasta", "r") as f:
    lines = f.readlines()

queries = {}
curr_id = None
curr_seq = []
for line in lines:
    line = line.strip()
    if line.startswith(">"):
        if curr_id:
            queries[curr_id] = "".join(curr_seq)
        curr_id = line[1:].split()[0]
        curr_seq = []
    else:
        curr_seq.append(line)
if curr_id:
    queries[curr_id] = "".join(curr_seq)

for qid, qspan, sspan in [("planted_q10_95pct_plus", "1..397", "5427..5826"), ("planted_q15_90pct_plus", "2..244", "12092..12340")]:
    qfile = Path(f"/tmp/{qid}.fasta")
    with open(qfile, "w") as f:
        f.write(f">{qid}\n{queries[qid]}\n")
    print(f"\n=======================================================")
    print(f"ALIGNMENT INSPECTION: {qid}")
    print(f"=======================================================")

    # BLAST+ pairwise outfmt 0
    cmd_bn0 = [
        "blastn", "-db", "data/lambda_phage", "-query", str(qfile),
        "-outfmt", "0", "-dust", "no", "-word_size", "11",
        "-reward", "2", "-penalty", "-3", "-gapopen", "5", "-gapextend", "2"
    ]
    res_bn0 = subprocess.run(cmd_bn0, capture_output=True, text=True, check=True)
    
    # blastcpp pairwise outfmt 0
    cmd_cpp0 = [
        "./build/blastcpp", "search", "--db", "data/lambda_phage.bidx", "--query", str(qfile),
        "--outfmt", "0", "--dust", "no", "--word-size", "11",
        "--reward", "2", "--penalty", "-3", "--gapopen", "5", "--gapextend", "2"
    ]
    res_cpp0 = subprocess.run(cmd_cpp0, capture_output=True, text=True, check=True)

    print("--- BLAST+ (outfmt 0) First Aligned Block ---")
    in_aln = False
    lines_shown = 0
    for line in res_bn0.stdout.splitlines():
        if "Query  " in line:
            in_aln = True
        if in_aln and lines_shown < 8:
            print("  " + line)
            lines_shown += 1
            if lines_shown == 8:
                break

    print("\n--- blastcpp (outfmt 0) First Aligned Block ---")
    in_aln = False
    lines_shown = 0
    for line in res_cpp0.stdout.splitlines():
        if "Query  " in line:
            in_aln = True
        if in_aln and lines_shown < 8:
            print("  " + line)
            lines_shown += 1
            if lines_shown == 8:
                break
