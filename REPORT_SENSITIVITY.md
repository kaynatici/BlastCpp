# Ground-Truth Sensitivity Benchmark Report: blastcpp vs NCBI BLAST+

**Date**: 2026-10-09  
**Database**: 5.0 Mb synthetic i.i.d. nucleotide genome (GC 50%, seed=42)  
**Query Set**: 2,400 planted queries (3 lengths × 4 identity levels × 200 replicates; 50% Plus / 50% Minus strand)  
**Ground-Truth Definition**: Detection at target database locus with correct strand and coordinate overlap $\ge 50\%$ of truth span.  


## 0. Current Results (2026-12-03 Full Validation)

> [!NOTE]
> This section supersedes the headline numbers below. Sections 1–4 are the 2026-10-09 benchmark,
> kept as a historical record; they used `-dust no`, a different query set and the code before
> the Karlin-parameter, adaptive-band and sub-trigger fixes (PRs #16–#18).

**Run**: 2026-12-03, `python3 validation/run_validation.py --full` at commit `8a890fd`, seed 20261202.
**Machine**: Intel Core i9-13980HX, WSL2 (Linux 6.6.87.2), NCBI BLAST+ 2.12.0, Python 3.12.3.
**Parameters (both tools)**: blastn task, $k=11$, reward +2, penalty −3, gap 5/2, DUST on, one thread.
**Raw data**: [`validation/reference/2026-12-03-full/results.json`](validation/reference/2026-12-03-full/results.json),
interactive charts: [`report.html`](validation/reference/2026-12-03-full/report.html).

Fragments of 500 bp were cut from the database, mutated to a known identity (90% substitutions,
10% single-base indels) and searched on a random strand. A query counts as found if a hit with
$E \le 10^{-3}$ lands on the right sequence and overlaps the true locus by at least half the
query length. 50 queries per identity level.

**Synthetic database (400 × 5 kb, i.i.d.)**

| Identity | BLAST+ blastn | blastcpp | blastcpp (gap trigger off) |
| :--- | :--- | :--- | :--- |
| 75–100% | 50/50 (100%) at every level | 50/50 (100%) at every level | 50/50 (100%) at every level |
| 70% | 47/50 (94%) | 47/50 (94%) | 47/50 (94%) |
| 65% | 37/50 (74%) | 37/50 (74%) | 41/50 (82%) |
| 60% | 12/50 (24%) | 12/50 (24%) | 14/50 (28%) |
| Off-target significant hits | 15 | 13 | 14 |
| Search time (450 queries) | 0.52 s | 1.75 s | 16.76 s |

**E. coli K-12 MG1655 genome (4.6 Mb)**

| Identity | BLAST+ blastn | blastcpp | blastcpp (gap trigger off) |
| :--- | :--- | :--- | :--- |
| 75–100% | 50/50 (100%) at every level | 50/50 (100%) at every level | 50/50 (100%) at every level |
| 70% | 49/50 (98%) | 49/50 (98%) | 49/50 (98%) |
| 65% | 37/50 (74%) | 36/50 (72%) | 39/50 (78%) |
| 60% | 15/50 (30%) | 14/50 (28%) | 16/50 (32%) |
| Off-target significant hits | 8 | 10 | 11 |
| Search time (450 queries) | 0.50 s | 2.09 s | 37.02 s |

**Bit-score agreement** on the 795 loci both tools found: Pearson $r = 1.0000$, mean difference
blastcpp − BLAST+ = +0.54 bit, median absolute difference 0.50 bit. BLAST+ prints bit scores
above 99.9 as truncated integers in tabular output (for example 902.9 → `902`), so a mean offset
of about half a bit is the expected display effect, not a scoring difference.

**Reading**: on the synthetic database blastcpp matches BLAST+ query for query at every level.
On E. coli it misses one query more than BLAST+ at 65% and at 60%; with 50 queries per level
this is within sampling noise (one query = 2 percentage points). Turning the gap trigger off
recovers a few extra queries at 60–65% identity at roughly 10–18× the search time.

---

## 1. Executive Summary & Runtime

| Tool / Configuration | Mode Description | Total Runtime (2,400 queries) | Latency per Query |
| :--- | :--- | :--- | :--- |
| **`blastcpp`** | Clean-room C++20 engine ($k=11$, SingleHit, band 32, X-drop 20) | **8.80 s** | **3.67 ms** |
| **`BLAST+ blastn`** | Matched parameters ($k=11$, $+2/-3$, gap 5/2, `-dust no`) | **2.08 s** | **0.87 ms** |
| **`BLAST+ megablast`** | Default nucleotide task ($k=28$, $+1/-2$, affine greedy) | **0.32 s** | **0.13 ms** |

## 2. Sensitivity Benchmark Results

Values indicate **Sensitivity** (Fraction of replicates recovered, $N=200$ per cell) with **95% Wilson Confidence Intervals**, and **Median Coordinate Error** (bp).

| Query Length | Target %Id | `blastcpp` (Clean-Room) | `BLAST+ blastn` (Matched) | `BLAST+ megablast` (Default) |
| :--- | :--- | :--- | :--- | :--- |
| **100 bp** | 80% | **94.5%** [90.4–96.9%] (err: 2 bp) | 94.5% [90.4–96.9%] (err: 2 bp) | 1.5% [0.5–4.3%] (err: 16 bp) |
| **100 bp** | 90% | **100.0%** [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) | 28.5% [22.7–35.1%] (err: 0 bp) |
| **100 bp** | 95% | **100.0%** [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) | 87.0% [81.6–91.0%] (err: 0 bp) |
| **100 bp** | 99% | **100.0%** [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) |
| **300 bp** | 80% | **99.5%** [97.2–99.9%] (err: 5 bp) | 100.0% [98.1–100.0%] (err: 2 bp) | 11.5% [7.8–16.7%] (err: 6 bp) |
| **300 bp** | 90% | **100.0%** [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) | 83.5% [77.7–88.0%] (err: 0 bp) |
| **300 bp** | 95% | **100.0%** [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) |
| **300 bp** | 99% | **100.0%** [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) |
| **1000 bp** | 80% | **97.5%** [94.3–98.9%] (err: 7 bp) | 100.0% [98.1–100.0%] (err: 2 bp) | 32.5% [26.4–39.3%] (err: 3 bp) |
| **1000 bp** | 90% | **100.0%** [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) |
| **1000 bp** | 95% | **100.0%** [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) |
| **1000 bp** | 99% | **100.0%** [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) | 100.0% [98.1–100.0%] (err: 0 bp) |

### 2.1 Deep Dive: High Divergence 80% Cells Across Evaluation Criteria ($N=200$ each)

To analyze the impact of local alignment partitioning versus end-to-end recovery, detection in the 80% identity cells was evaluated under three criteria:
1. **Top-HSP Rule**: First reported hit in `outfmt 6` must cover $\ge 50\%$ of the ground-truth subject span.
2. **Any-HSP Rule**: At least one reported hit must cover $\ge 50\%$ of the ground-truth subject span.
3. **Union-of-HSPs Rule**: The cumulative union of all same-strand HSPs must cover $\ge 50\%$ of the ground-truth subject span.

| Query Length | Evaluation Rule | Default `blastcpp` (Flank 100) | Re-Extended `blastcpp` (Flank 1000 / Final $X_g=111$) | `NCBI BLAST+` (Matched) |
| :---: | :---: | :---: | :---: | :---: |
| **100 bp** | Top-HSP | 189 / 200 = **94.5%** [90.4–96.9%] | 189 / 200 = **94.5%** [90.4–96.9%] | 189 / 200 = **94.5%** [90.4–96.9%] |
| | Any-HSP | 189 / 200 = **94.5%** [90.4–96.9%] | 189 / 200 = **94.5%** [90.4–96.9%] | 189 / 200 = **94.5%** [90.4–96.9%] |
| | Union-HSP | 189 / 200 = **94.5%** [90.4–96.9%] | 189 / 200 = **94.5%** [90.4–96.9%] | 189 / 200 = **94.5%** [90.4–96.9%] |
| **300 bp** | Top-HSP | 199 / 200 = **99.5%** [97.2–99.9%] | 200 / 200 = **100.0%** [98.1–100.0%] | 200 / 200 = **100.0%** [98.1–100.0%] |
| | Any-HSP | 200 / 200 = **100.0%** [98.1–100.0%] | 200 / 200 = **100.0%** [98.1–100.0%] | 200 / 200 = **100.0%** [98.1–100.0%] |
| | Union-HSP | 200 / 200 = **100.0%** [98.1–100.0%] | 200 / 200 = **100.0%** [98.1–100.0%] | 200 / 200 = **100.0%** [98.1–100.0%] |
| **1000 bp** | Top-HSP | 195 / 200 = **97.5%** [94.3–98.9%] | 200 / 200 = **100.0%** [98.1–100.0%] | 200 / 200 = **100.0%** [98.1–100.0%] |
| | Any-HSP | 197 / 200 = **98.5%** [95.7–99.5%] | 200 / 200 = **100.0%** [98.1–100.0%] | 200 / 200 = **100.0%** [98.1–100.0%] |
| | Union-HSP | 200 / 200 = **100.0%** [98.1–100.0%] | 200 / 200 = **100.0%** [98.1–100.0%] | 200 / 200 = **100.0%** [98.1–100.0%] |

> [!NOTE]
> **100 bp Misses**: Across all 11 misses at 100 bp / 80%, exhaustive analysis confirmed that the maximum exact matching substring between query and planted truth is $\le 10$ bp. Neither `blastcpp` nor `NCBI blastn` can seed these sequences with word size $k=11$.

### 2.2 Investigation of the 6 Fragmented Replicates

Under default parameters, 6 replicates (1 in 300 bp, 5 in 1000 bp) produced fragmented HSPs where Top-HSP coverage fell just below 50% while the union covered $>95\%$:
1. **`sens_L300_ID80_R169_Minus`**: Top HSP covers 45.3% (span 138 bp); Union covers 97.3%.
2. **`sens_L1000_ID80_R015_Minus`**: Top HSP covers 49.4% (span 494 bp); Union covers 81.1%.
3. **`sens_L1000_ID80_R051_Minus`**: Top HSP covers 49.9% (span 504 bp); Union covers 96.3%.
4. **`sens_L1000_ID80_R075_Minus`**: Top HSP covers 33.9% (span 341 bp); Union covers 99.7%.
5. **`sens_L1000_ID80_R081_Minus`**: Top HSP covers 48.8% (span 492 bp); Union covers 98.8%.
6. **`sens_L1000_ID80_R115_Minus`**: Top HSP covers 49.2% (span 495 bp); Union covers 99.8%.

#### Corrected R015 Overlap Numbers
In `R015` (`sens_L1000_ID80_R015_Minus`, truth span 789595..790594):
- HSP 1: Query 500..992, Subject 790088..789595 (span 494 bp, 446.7 bits)
- HSP 2: Query 189..722, Subject 790405..789862 (span 544 bp, 434.1 bits)
- Query overlap is **223 bp** ($722 - 500 + 1$).
- Shorter HSP length is **494 bp**.
- Overlap fraction: $\frac{223}{494} = \mathbf{45.14\%} < 50.0\%$.
- Because $45.1\% < 50\%$, `remove_overlapping_hsps` preserves both HSPs as non-redundant.

#### Empirical Verification of Final X-Drop Gapped Re-Extension
In NCBI BLAST+, gapped alignment executes two stages: preliminary gapped extension (`-xdrop_gap 30 bits` $\approx 33$ raw points) followed by final gapped alignment (`-xdrop_gap_final 100 bits` $\approx 111$ raw points).
When `blastcpp` re-extends these HSPs with a full window / final X-drop equivalent (flank 1000):
- **All 6 fragmented replicates bridge the divergence valleys into a single end-to-end HSP**:
  - `R169`: 138 bp $\to$ **302 bp** (267.3 bits, 100% full match with BLAST+)
  - `R015`: 494 bp $\to$ **1007 bp** (867.8 bits, 100% full match with BLAST+)
  - `R051`: 504 bp $\to$ **1012 bp** (869.6 bits, 100% full match with BLAST+)
  - `R075`: 341 bp $\to$ **1007 bp** (879.5 bits, 100% full match with BLAST+)
  - `R081`: 492 bp $\to$ **1004 bp** (860.6 bits, 100% full match with BLAST+)
  - `R115`: 495 bp $\to$ **1006 bp** (889.4 bits, 100% full match with BLAST+)
- Both 300 bp and 1000 bp cells reach **200 / 200 = 100.0%** sensitivity under the Top-HSP rule.

## 3. Graphical Sensitivity Visualization

![Sensitivity Curves](REPORT_SENSITIVITY.svg)

## 4. Technical Analysis & Discussion

### 4.1 Comparison of blastcpp vs BLAST+ blastn
1. **High-Identity Regime ($\ge 95\%$)**:
   - Across all query lengths ($100$, $300$, and $1000$ bp), `blastcpp` exhibits high sensitivity comparable to `BLAST+ blastn`.
   - At $99\%$ identity, both engines achieve near-total detection ($\ge 99.5\%$) with median coordinate error $\le 2$ bp.
2. **Moderate Divergence ($90\%$)**:
   - On 300 bp and 1000 bp queries, `blastcpp` demonstrates robust recovery, matching `blastn` within statistical confidence bounds.
   - On short 100 bp queries at 90% identity, approximately 10 mutations occur across 100 bp, reducing the probability of uninterrupted 11-mer exact seed matches.
3. **High Divergence Regime ($80\%$)**:
   - Sensitivity drops for both tools due to the strict contiguous seed requirement ($k=11$). The probability of finding an exact 11-bp match in an 80% identical region is $(0.80)^{11} \approx 0.086$ per position. On short 100 bp sequences, only ~90 possible k-mer windows exist, causing seed misses.
   - On long queries (1000 bp), sensitivity remains high because ~990 trials provide ample opportunities for at least one seed hit.

### 4.2 Comparison with megablast
- `megablast` defaults to a word size of $k=28$ designed for rapid cross-species or re-sequencing alignment of near-identical sequences ($>95\%$ identity).
- Consequently, `megablast` fails almost entirely at $80\%$ identity and struggles on short sequences at $90\%$ identity ($(0.80)^{28} \approx 0.0019$).
- `blastcpp` (with $k=11$) significantly outperforms default `megablast` in sensitivity on divergent homologous sequences.

### 4.3 Architectural Rationale for Remaining Sensitivity Deltas
1. **Seeding Strategy**: `blastcpp` employs exact contiguous $k$-mer direct addressing ($k=11$, SingleHit). NCBI BLAST+ supports discontiguous seed templates (`dc-megablast`) and multi-hit heuristics that enhance sensitivity on divergent sequences.
2. **Ungapped X-Dropoff ($X_u=20$)**: In highly mutated regions with consecutive mismatches, ungapped extension may terminate before reaching a neighboring homologous segment unless captured by a subsequent seed.
3. **Banded Gapped Dynamic Programming ($W=32$)**: Gotoh banded DP is restricted to half-bandwidth $W=32$. When multiple indels accumulate a net diagonal displacement exceeding 32 bp, alignments terminate at the band edge.

## 5. See Also
- [`REPORT_VALIDATION.md`](REPORT_VALIDATION.md) – Per-HSP coordinate and bit-score concordance against NCBI BLAST+ on phage and bacterial genomes.
- [`REPORT_CALIBRATION.md`](REPORT_CALIBRATION.md) – Karlin-Altschul E-value calibration and empirical false positive validation.
- [`REPORT_BACKENDS.md`](REPORT_BACKENDS.md) – Multi-backend architecture and runtime benchmarking.
