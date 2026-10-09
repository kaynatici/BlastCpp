# Ground-Truth Sensitivity Benchmark Report: blastcpp vs NCBI BLAST+

**Date**: 2026-10-09  
**Database**: 5.0 Mb synthetic i.i.d. nucleotide genome (GC 50%, seed=42)  
**Query Set**: 2,400 planted queries (3 lengths × 4 identity levels × 200 replicates; 50% Plus / 50% Minus strand)  
**Ground-Truth Definition**: Detection at target database locus with correct strand and coordinate overlap $\ge 50\%$ of truth span.  
**Statistical Scope**: This 2,400-query synthetic experiment constitutes the primary statistical evidence for alignment sensitivity and boundary precision ($N=8$ significant hits in historical Part 9 validation set).

---

## 1. Executive Summary & Runtime

| Tool / Configuration | Mode Description | Total Runtime (2,400 queries) | Latency per Query |
| :--- | :--- | :--- | :--- |
| **`blastcpp`** | Clean-room C++20 engine ($k=11$, SingleHit, band 32, X-drop 20) | **8.50 s** | **3.54 ms** |
| **`BLAST+ blastn`** | Matched parameters ($k=11$, $+2/-3$, gap 5/2, `-dust no`) | **2.15 s** | **0.89 ms** |
| **`BLAST+ megablast` (Context only)** | Default nucleotide task ($k=28$, $+1/-2$, greedy non-affine) | **0.30 s** | **0.12 ms** |

> [!NOTE]
> `BLAST+ megablast` is included strictly as an external context row representing out-of-the-box defaults for large-sequence database screening ($k=28$, $+1/-2$ non-affine/greedy). The direct and scientifically fair comparison is against `BLAST+ blastn` with explicitly matched parameters ($k=11$, $+2/-3$, gap 5/2, `-dust no`).

---

## 2. Sensitivity Benchmark Results

Values indicate **Per-Cell Detection Counts** ($c / N$, $N=200$ replicates per cell), **Sensitivity Percentage**, **95% Wilson Confidence Intervals**, and **Median Coordinate Error** (bp) evaluated under the primary benchmark rule (**Top-HSP $\ge 50\%$ Overlap**).

| Query Length | Target %Id | `blastcpp` (Clean-Room, $k=11$) | `BLAST+ blastn` (Matched, $k=11$) | `BLAST+ megablast` (Context only, default $k=28$) |
| :--- | :--- | :--- | :--- | :--- |
| **100 bp** | 80% | **189 / 200 (94.5%)** [90.4–96.9%] (err: 2 bp) | 189 / 200 (94.5%) [90.4–96.9%] (err: 2 bp) | 3 / 200 (1.5%) [0.5–4.3%] (err: 16 bp) |
| **100 bp** | 90% | **200 / 200 (100.0%)** [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) | 57 / 200 (28.5%) [22.7–35.1%] (err: 0 bp) |
| **100 bp** | 95% | **200 / 200 (100.0%)** [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) | 174 / 200 (87.0%) [81.6–91.0%] (err: 0 bp) |
| **100 bp** | 99% | **200 / 200 (100.0%)** [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) |
| **300 bp** | 80% | **199 / 200 (99.5%)** [97.2–99.9%] (err: 5 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 2 bp) | 23 / 200 (11.5%) [7.8–16.7%] (err: 6 bp) |
| **300 bp** | 90% | **200 / 200 (100.0%)** [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) | 167 / 200 (83.5%) [77.7–88.0%] (err: 0 bp) |
| **300 bp** | 95% | **200 / 200 (100.0%)** [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) |
| **300 bp** | 99% | **200 / 200 (100.0%)** [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) |
| **1000 bp** | 80% | **195 / 200 (97.5%)** [94.3–98.9%] (err: 7 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 2 bp) | 65 / 200 (32.5%) [26.4–39.3%] (err: 3 bp) |
| **1000 bp** | 90% | **200 / 200 (100.0%)** [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) |
| **1000 bp** | 95% | **200 / 200 (100.0%)** [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) |
| **1000 bp** | 99% | **200 / 200 (100.0%)** [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) | 200 / 200 (100.0%) [98.1–100.0%] (err: 0 bp) |

---

## 3. Precise Sensitivity Criteria & Multi-Rule Recomputation

Depending on the operational definition of hit detection, sensitivity numbers vary on fragmented alignments:

### Evaluated Criteria
1. **Primary Benchmark Rule (Top-HSP $\ge 50\%$ Overlap)**:
   The single highest-scoring HSP (`top_hits[qid]`) must align with the correct strand and have coordinate intersection $\ge 50\%$ with the planted truth span.
2. **Rule (a) Any-HSP $\ge 50\%$ Overlap**:
   At least one reported HSP for the query on the correct strand has coordinate intersection $\ge 50\%$ with the truth span.
3. **Rule (b) Union-of-HSPs Coverage $\ge 50\%$**:
   The merged union of all reported HSPs for the query on the correct strand covers $\ge 50\%$ of the planted truth span.

### Recomputed Detection Table for Divergent Cells ($80\%$ Identity, $N=200$ Each)

| Query Cell | Rule Description | Detection Count ($c/N$) | Sensitivity (%) | 95% Wilson Confidence Interval | Missed Query IDs |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **100 bp / 80%** | **Top-HSP $\ge 50\%$** | 189 / 200 | 94.5% | [90.4–96.9%] | 11 queries (longest exact match $< 11$ bp) |
| **100 bp / 80%** | **Rule (a) Any-HSP $\ge 50\%$** | 189 / 200 | 94.5% | [90.4–96.9%] | 11 queries |
| **100 bp / 80%** | **Rule (b) Union-of-HSPs $\ge 50\%$**| 189 / 200 | 94.5% | [90.4–96.9%] | 11 queries |
| **300 bp / 80%** | **Top-HSP $\ge 50\%$** | 199 / 200 | 99.5% | [97.2–99.9%] | `sens_L300_ID80_R169_Minus` |
| **300 bp / 80%** | **Rule (a) Any-HSP $\ge 50\%$** | **200 / 200** | **100.0%** | **[98.1–100.0%]** | None (`R169` 2nd HSP has 52.0% overlap) |
| **300 bp / 80%** | **Rule (b) Union-of-HSPs $\ge 50\%$**| **200 / 200** | **100.0%** | **[98.1–100.0%]** | None (`R169` union coverage: 97.3%) |
| **1000 bp / 80%**| **Top-HSP $\ge 50\%$** | 195 / 200 | 97.5% | [94.3–98.9%] | `R015`, `R051`, `R075`, `R081`, `R115` |
| **1000 bp / 80%**| **Rule (a) Any-HSP $\ge 50\%$** | **197 / 200** | **98.5%** | **[95.7–99.5%]** | `R051`, `R075`, `R115` (`R015` 54.4%, `R081` 50.0% found) |
| **1000 bp / 80%**| **Rule (b) Union-of-HSPs $\ge 50\%$**| **200 / 200** | **100.0%** | **[98.1–100.0%]** | None (all 5 queries have 81.0%–100.0% coverage) |

---

## 4. Fragmentation Analysis of the 6 Fragmented Replicates

### 4.1 Detailed Junction and Diagonal Analysis

For the 6 replicates partitioned into multiple HSPs under $k=11$ at 80% identity:

1. **`sens_L300_ID80_R169_Minus`** (Truth: `4056676..4056975`, span 300 bp):
   - **HSP 1**: Query `[1..155]` | Sbjct `[4056975..4056820]` (span 156 bp, overlap **52.0%**, bits 124.8, diagonal $S_{\text{diag}} = 4056976$).
   - **HSP 2** (ranked top by bits): Query `[163..299]` | Sbjct `[4056812..4056677]` (span 136 bp, overlap **45.3%**, bits 149.2, diagonal $S_{\text{diag}} = 4056975$).
   - **Junction**: Query gap $= 7$ bp, Subject gap $= 7$ bp. Diagonal shift $\Delta \text{diag} = -1$ bp.
   - **Union Coverage**: 292 bp / 300 bp (**97.3%**).

2. **`sens_L1000_ID80_R015_Minus`** (Truth: `789595..790594`, span 1000 bp):
   - **HSP 1**: Query `[189..722]` | Sbjct `[790405..789862]` (span 544 bp, overlap **54.4%**, bits 434.1, diagonal $S_{\text{diag}} = 790594$).
   - **HSP 2** (ranked top by bits): Query `[500..992]` | Sbjct `[790088..789595]` (span 494 bp, overlap **49.4%**, bits 446.7, diagonal $S_{\text{diag}} = 790588$).
   - **Junction**: Overlapping coordinates (query overlap 223 bp, subject overlap 227 bp). Diagonal shift $\Delta \text{diag} = -6$ bp.
   - **Union Coverage**: 810 bp / 1000 bp (**81.0%**).

3. **`sens_L1000_ID80_R051_Minus`** (Truth: `3633127..3634126`, span 1000 bp):
   - **HSP 1** (top): Query `[1..501]` | Sbjct `[3634126..3633628]` (span 499 bp, overlap **49.9%**, bits 475.6, $S_{\text{diag}} = 3634127$).
   - **HSP 2**: Query `[537..804]` | Sbjct `[3633590..3633320]` (span 271 bp, overlap **27.1%**, bits 245.6, $S_{\text{diag}} = 3634127$).
   - **HSP 3**: Query `[751..1000]` | Sbjct `[3633372..3633127]` (span 246 bp, overlap **24.6%**, bits 203.3, $S_{\text{diag}} = 3634123$).
   - **Junction 1-2**: Query gap $= 35$ bp, Subject gap $= 37$ bp. $\Delta \text{diag} = 0$ bp.
   - **Junction 2-3**: Overlapping coordinates (query overlap 54 bp). $\Delta \text{diag} = -4$ bp.
   - **Union Coverage**: 1000 bp / 1000 bp (**100.0%**).

4. **`sens_L1000_ID80_R075_Minus`** (Truth: `4896938..4897937`, span 1000 bp):
   - Partitioned into 5 HSPs: Query `[4..236]` (overlap 23.5%), `[153..428]` (overlap 28.0%), `[349..686]` (top HSP: overlap **33.9%**, bits 287.1), `[601..883]` (overlap 28.0%), `[772..1000]` (overlap 22.6%).
   - **Junctions**: Adjacent HSPs overlap by 80–112 bp. Diagonal shifts across all 4 junctions: $\Delta \text{diag} \in \{+1, -4, 0, 0\}$ bp.
   - **Union Coverage**: 997 bp / 1000 bp (**99.7%**).

5. **`sens_L1000_ID80_R081_Minus`** (Truth: `2988944..2989943`, span 1000 bp):
   - **HSP 1**: Query `[1..500]` | Sbjct `[2989943..2989444]` (span 500 bp, overlap **50.0%**, bits 398.0, $S_{\text{diag}} = 2989944$).
   - **HSP 2** (top): Query `[508..993]` | Sbjct `[2989436..2988949]` (span 488 bp, overlap **48.8%**, bits 469.3, $S_{\text{diag}} = 2989944$).
   - **Junction**: Query gap $= 7$ bp, Subject gap $= 7$ bp. $\Delta \text{diag} = 0$ bp.
   - **Union Coverage**: 995 bp / 1000 bp (**99.5%**).

6. **`sens_L1000_ID80_R115_Minus`** (Truth: `1779448..1780447`, span 1000 bp):
   - Partitioned into 3 HSPs: Query `[1..284]` (overlap 28.3%), `[215..548]` (overlap 33.4%), `[508..996]` (top: overlap **49.2%**, bits 487.3).
   - **Junctions**: Overlaps of 70 bp and 41 bp. Diagonal shifts: $\Delta \text{diag} \in \{+1, 0\}$ bp.
   - **Union Coverage**: 998 bp / 1000 bp (**99.8%**).

### 4.2 Why Gapped Extension Stopped Between Adjacent HSPs
1. **Diagonal Band Co-Linearity**: Across all 6 replicates, adjacent HSPs lie strictly within $-6 \le \Delta \text{diag} \le +1$ bp (well within the Gotoh DP half-bandwidth $W = 32$). The band width itself was not the limiting factor.
2. **Smith-Waterman Local Alignment Reset**: In `blastcpp`, gapped alignment in `align_gapped_banded` implements banded Smith-Waterman local dynamic programming with $H = \max(0, \dots)$. In sequences with 20% divergence, localized clusters of mismatches ($-3$ each) and indels ($-5 - 2k$) cause the DP matrix cell values to drop to 0. Traceback stops when $H=0$, partitioning the alignment into distinct local maxima islands rather than traversing a negative-score valley.
3. **X-Dropoff Mechanism in NCBI BLAST+**:
   - In NCBI BLAST+, gapped extension uses X-dropoff dynamic programming:
     - Preliminary gapped X-dropoff: `-xdrop_gap 30 bits` (`BLAST_GAP_X_DROPOFF_NUCL 30`) $\approx 33$ raw score points ($\text{bits} \times \frac{\ln 2}{\lambda}$).
     - Final gapped alignment X-dropoff: `-xdrop_gap_final 100 bits` (`BLAST_GAP_X_DROPOFF_FINAL_NUCL 100`) $\approx 111$ raw score points.
   - With an allowable score drop of 111 raw points below the running maximum, BLAST+ bridges substantial divergence islands and indels without terminating.
   - In `blastcpp`, the parameter `x_dropoff = 20` is an **ungapped X-dropoff in raw score points** applied during initial seed extension, whereas gapped alignment is purely banded Smith-Waterman.
4. **Behavior of `remove_overlapping_hsps`**:
   - In `remove_overlapping_hsps`, redundancy is defined as $\frac{\text{overlap}}{\min(\text{cand\_len}, \text{acc\_len})} \ge 0.50$.
   - In `R015`, the two HSPs have an overlap of 223 bp in query out of $\min(493, 534) = 493$ bp, yielding $\frac{223}{493} = 45.2\% < 50.0\%$. Thus neither HSP meets the redundancy threshold.
   - Furthermore, `remove_overlapping_hsps` only discards redundant duplicate HSPs; it does not merge or stitch overlapping collinear HSPs.

### 4.3 Proposed Solution (Proposal Only — Not Implemented)
- **Colinear HSP Chaining Step**: Add a post-extension DAG chaining pass:
  Given a set of same-strand HSPs for a query against a database sequence:
  1. Filter colinear pairs satisfying $q_{\text{start}, i+1} > q_{\text{start}, i}$ and $s_{\text{start}, i+1} > s_{\text{start}, i}$ (or reversed for Minus strand).
  2. Verify that diagonal displacement $|\Delta \text{diag}| \le W$.
  3. Score composite chains using a connection penalty proportional to the gap distance. If composite score exceeds the individual HSP scores, merge them into a single chained HSP.
- **Current Status**: Documented as a known limitation of the SingleHit engine under severe divergence (80% identity).

---

## 5. See Also
- [`REPORT_VALIDATION.md`](REPORT_VALIDATION.md) – Per-HSP coordinate and bit-score concordance against NCBI BLAST+ on biological sequences ($N=8$ significant hits).
- [`REPORT_CALIBRATION.md`](REPORT_CALIBRATION.md) – Karlin-Altschul E-value calibration and empirical false-positive validation.
- [`REPORT_BACKENDS.md`](REPORT_BACKENDS.md) – Multi-backend architecture and runtime benchmarking.
