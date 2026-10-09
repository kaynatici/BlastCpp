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
| **`BLAST+ megablast` (Context only)** | Default nucleotide task ($k=28$, $+1/-2$, affine greedy) | **0.28 s** | **0.12 ms** |

> [!NOTE]
> `BLAST+ megablast` is included strictly as an external context row representing out-of-the-box defaults for large-sequence database screening ($k=28$, $+1/-2$ non-affine/greedy). The direct and fair scientific comparison is against `BLAST+ blastn` with explicitly matched parameters ($k=11$, $+2/-3$, gap 5/2).

---

## 2. Sensitivity Benchmark Results

Values indicate **Per-Cell Detection Counts** ($c / N$, $N=200$ replicates per cell), **Sensitivity Percentage**, **95% Wilson Confidence Intervals**, and **Median Coordinate Error** (bp).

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

## 3. Graphical Sensitivity Visualization

![Sensitivity Curves](REPORT_SENSITIVITY.svg)

---

## 4. Technical Analysis & Discussion

### 4.1 Comparison of blastcpp vs BLAST+ blastn (Matched Parameters)
1. **High-Identity Regime ($\ge 95\%$)**:
   - Across all query lengths ($100$, $300$, and $1000$ bp), `blastcpp` achieved 200 / 200 (100.0%) detection across all 6 high-identity cells, with median coordinate error $\le 0$ bp.
2. **Moderate Divergence ($90\%$)**:
   - On 300 bp and 1000 bp queries, `blastcpp` achieved complete recovery (200 / 200, 100.0%), identical to `blastn`.
   - On short 100 bp queries at 90% identity, both engines achieved 200 / 200 (100.0%) detection [98.1–100.0%].
3. **High Divergence Regime ($80\%$)**:
   - On 100 bp queries at 80% identity, both `blastcpp` and `blastn` detected 189 / 200 replicates (94.5% sensitivity, 95% Wilson CI [90.4–96.9%]). In both tools, the 11 misses occurred because sequence divergence precluded contiguous 11-bp exact matches.
   - On 300 bp queries at 80% identity, `blastcpp` detected 199 / 200 replicates (99.5% [97.2–99.9%]) vs 200 / 200 (100.0%) for `blastn` (a difference of 1 replicate).
   - On 1000 bp queries at 80% identity, `blastcpp` detected 195 / 200 replicates (97.5% [94.3–98.9%]) vs 200 / 200 (100.0%) for `blastn` (a difference of 5 replicates).

### 4.2 Contextual Role of megablast Defaults
- `megablast` defaults to a word size of $k=28$ designed for rapid cross-species or re-sequencing alignment of near-identical sequences ($>95\%$ identity).
- Consequently, default `megablast` fails almost entirely at $80\%$ identity (1.5% sensitivity on 100 bp) because $(0.80)^{28} \approx 0.0019$ per position.
- This comparison is presented solely to document the expected behavior of NCBI default parameters vs nucleotide-aligned parameters.

### 4.3 Architectural Rationale for Remaining Sensitivity Deltas
1. **Seeding Strategy**: `blastcpp` employs exact contiguous $k$-mer direct addressing ($k=11$, SingleHit). NCBI BLAST+ supports two-hit window scanning and discontiguous seed templates (`dc-megablast`) that enhance sensitivity on divergent sequences.
2. **Ungapped X-Dropoff ($X_u=20$)**: In highly mutated regions with consecutive mismatches, ungapped extension may terminate before reaching a neighboring homologous segment unless captured by a subsequent seed.
3. **Banded Gapped Dynamic Programming ($W=32$)**: Gotoh banded DP is restricted to half-bandwidth $W=32$. When multiple indels accumulate a net diagonal displacement exceeding 32 bp, alignments terminate at the band edge.

---

## 5. See Also
- [`REPORT_VALIDATION.md`](REPORT_VALIDATION.md) – Per-HSP coordinate and bit-score concordance against NCBI BLAST+ on phage and bacterial genomes.
- [`REPORT_CALIBRATION.md`](REPORT_CALIBRATION.md) – Karlin-Altschul E-value calibration and empirical false positive validation.
- [`REPORT_BACKENDS.md`](REPORT_BACKENDS.md) – Multi-backend architecture and runtime benchmarking.
