# Ground-Truth Sensitivity Benchmark Report: blastcpp vs NCBI BLAST+

**Date**: 2026-10-09  
**Database**: 5.0 Mb synthetic i.i.d. nucleotide genome (GC 50%, seed=42)  
**Query Set**: 2,400 planted queries (3 lengths × 4 identity levels × 200 replicates; 50% Plus / 50% Minus strand)  
**Ground-Truth Definition**: Detection at target database locus with correct strand and coordinate overlap $\ge 50\%$ of truth span.  

## 1. Executive Summary & Runtime

| Tool / Configuration | Mode Description | Total Runtime (2,400 queries) | Latency per Query |
| :--- | :--- | :--- | :--- |
| **`blastcpp`** | Clean-room C++20 engine ($k=11$, SingleHit, band 32, X-drop 20) | **7.76 s** | **3.24 ms** |
| **`BLAST+ blastn`** | Matched parameters ($k=11$, $+2/-3$, gap 5/2, `-dust no`) | **1.91 s** | **0.80 ms** |
| **`BLAST+ megablast`** | Default nucleotide task ($k=28$, $+1/-2$, affine greedy) | **0.28 s** | **0.12 ms** |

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
