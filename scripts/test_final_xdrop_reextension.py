import json
from pathlib import Path
from collections import defaultdict

with open("data/sensitivity/synth_db_5mb.fasta") as f:
    db_seq = "".join(l.strip() for l in f if not l.startswith(">"))

with open("data/sensitivity_truth.json") as f:
    truth_map = {t["query_id"]: t for t in json.load(f)}

queries = {}
cur_id = None
cur_seq = []
with open("data/sensitivity/queries_80pct.fasta") as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            if cur_id:
                queries[cur_id] = "".join(cur_seq)
            cur_id = line[1:].split()[0]
            cur_seq = []
        else:
            cur_seq.append(line)
    if cur_id:
        queries[cur_id] = "".join(cur_seq)

def reverse_complement(seq):
    comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
    return "".join(comp.get(b, 'N') for b in reversed(seq))

# Parse top HSP from TSV
top_hsps = {}
with open("data/sensitivity/blastcpp_80pct_standard.tsv") as f:
    for line in f:
        if not line.strip() or line.startswith("#"):
            continue
        p = line.split("\t")
        qid = p[0]
        if qid not in top_hsps:
            top_hsps[qid] = {
                "qstart": int(p[6]), "qend": int(p[7]),
                "sstart": int(p[8]), "send": int(p[9]),
                "bits": float(p[11])
            }

def xdrop_gapped_extend(q_seq, s_seq, q_seed, s_seed, x_drop=111, match=2, mismatch=-3, gap_open=5, gap_extend=2):
    def extend_dir(q_sub, s_sub):
        M = {0: 0}
        Ix = {}
        Iy = {}
        best_score = 0
        best_i = 0
        best_j = 0
        min_j = 0
        max_j = 0
        
        for i in range(1, len(q_sub) + 1):
            qc = q_sub[i - 1]
            new_M = {}
            new_Ix = {}
            new_Iy = {}
            row_best = -10**9
            cur_min_j = max(1, min_j)
            cur_max_j = min(len(s_sub), max_j + 2)
            new_active_min = None
            new_active_max = None
            
            for j in range(cur_min_j, cur_max_j + 1):
                sc = s_sub[j - 1]
                s_char = match if qc == sc else mismatch
                
                prev_diag = max(
                    M.get(j - 1, -10**9),
                    Ix.get(j - 1, -10**9),
                    Iy.get(j - 1, -10**9)
                ) if (j - 1 in M or j - 1 in Ix or j - 1 in Iy) else -10**9
                
                m_val = prev_diag + s_char if prev_diag > -10**8 else -10**9
                
                prev_iy_same = Iy.get(j, -10**9) - gap_extend if j in Iy else -10**9
                prev_iy_open = max(M.get(j, -10**9), Ix.get(j, -10**9)) - (gap_open + gap_extend) if (j in M or j in Ix) else -10**9
                iy_val = max(prev_iy_same, prev_iy_open)
                
                prev_ix_same = new_Ix.get(j - 1, -10**9) - gap_extend if (j - 1 in new_Ix) else -10**9
                prev_ix_open = max(new_M.get(j - 1, -10**9), new_Iy.get(j - 1, -10**9)) - (gap_open + gap_extend) if (j - 1 in new_M or j - 1 in new_Iy) else -10**9
                ix_val = max(prev_ix_same, prev_ix_open)
                
                cell_max = max(m_val, ix_val, iy_val)
                if cell_max >= best_score - x_drop:
                    new_M[j] = m_val
                    new_Ix[j] = ix_val
                    new_Iy[j] = iy_val
                    row_best = max(row_best, cell_max)
                    if cell_max > best_score:
                        best_score = cell_max
                        best_i = i
                        best_j = j
                    if new_active_min is None:
                        new_active_min = j
                    new_active_max = j
            
            if new_active_min is None:
                break
            min_j = new_active_min
            max_j = new_active_max
            
        return best_score, best_i, best_j

    q_right = q_seq[q_seed:]
    s_right = s_seq[s_seed:]
    score_r, end_qi, end_si = extend_dir(q_right, s_right)
    
    q_left = q_seq[:q_seed][::-1]
    s_left = s_seq[:s_seed][::-1]
    score_l, beg_qi, beg_si = extend_dir(q_left, s_left)
    
    total_score = score_r + score_l
    q_start = q_seed - beg_qi
    q_end = q_seed + end_qi
    s_start = s_seed - beg_si
    s_end = s_seed + end_si
    return total_score, q_start, q_end, s_start, s_end

frag_ids = [
    "sens_L300_ID80_R169_Minus",
    "sens_L1000_ID80_R015_Minus",
    "sens_L1000_ID80_R051_Minus",
    "sens_L1000_ID80_R075_Minus",
    "sens_L1000_ID80_R081_Minus",
    "sens_L1000_ID80_R115_Minus"
]

print("Testing X-drop gapped re-extension with seed from Top HSP...")
for qid in frag_ids:
    t = truth_map[qid]
    qseq = queries[qid]
    hsp = top_hsps[qid]
    
    # Extract subject window covering truth with margin
    s_min = max(0, t["sstart"] - 200)
    s_max = min(len(db_seq), t["send"] + 200)
    s_sub = db_seq[s_min:s_max]
    
    # Coordinate mapping:
    # If Minus strand: query aligns to reverse-complement of subject
    if t["strand"] == "Minus":
        s_oriented = reverse_complement(s_sub)
        # s_min on plus corresponds to len(s_oriented) - 1 on minus
        # hsp['sstart'] in DB coordinates:
        # map hsp['sstart'] to index in s_oriented
        s_seed = s_max - hsp['sstart']
    else:
        s_oriented = s_sub
        s_seed = hsp['sstart'] - 1 - s_min
        
    q_seed = hsp['qstart'] - 1
    
    score_33, q0_33, q1_33, s0_33, s1_33 = xdrop_gapped_extend(qseq, s_oriented, q_seed, s_seed, x_drop=33)
    score_111, q0_111, q1_111, s0_111, s1_111 = xdrop_gapped_extend(qseq, s_oriented, q_seed, s_seed, x_drop=111)
    
    tlen = t["target_length"]
    cov_33 = (s1_33 - s0_33) / tlen
    cov_111 = (s1_111 - s0_111) / tlen
    
    print(f"\n{qid} (target_len={tlen}):")
    print(f"  Existing blastcpp Top HSP: span={abs(hsp['send']-hsp['sstart'])+1} bp, cov={abs(hsp['send']-hsp['sstart'])+1/tlen*100:.1f}%")
    print(f"  X_drop = 33 raw (30 bits):  Score={score_33:4d}, Span={s1_33-s0_33} bp, Coverage={cov_33*100:5.1f}%")
    print(f"  X_drop = 111 raw (100 bits): Score={score_111:4d}, Span={s1_111-s0_111} bp, Coverage={cov_111*100:5.1f}%")
