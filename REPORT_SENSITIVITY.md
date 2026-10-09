# Ground-Truth Sensitivity Benchmark Report: blastcpp vs NCBI BLAST+

**Date**: 2026-10-09  
**Database**: 5.0 Mb synthetic i.i.d. nucleotide genome (GC 50%, seed=42)  
**Query Set**: 2,400 planted queries (3 lengths × 4 identity levels × 200 replicates; 50% Plus / 50% Minus strand)  
**Ground-Truth Definition**: Detection at target database locus with correct strand and coordinate overlap $\ge 50\%$ of truth span.  
**Statistical Scope**: This 2,400-query synthetic experiment constitutes the primary statistical evidence for alignment sensitivity and boundary precision.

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

## 4. Technical Analysis & Investigation of Misses

### 4.1 Diagnosis of High-Divergence Misses (80% Identity)

#### Case A: 100 bp / 80% Identity (11 Misses in Both Tools)
Both `blastcpp` and `BLAST+ blastn` missed the exact same 11 queries (`189 / 200` found):
- **Missed Query IDs**: `sens_L100_ID80_R002_Plus`, `R013_Minus`, `R015_Minus`, `R025_Minus`, `R070_Plus`, `R079_Minus`, `R081_Minus`, `R108_Plus`, `R152_Plus`, `R158_Plus`, `R163_Minus`.
- **Longest Exact Match Analysis**: Computing the longest contiguous exact substring shared between the query and the planted target locus in the database reveals that **in all 11 misses, the longest exact match is $< 11$ bp** (nine queries have max 10 bp, two queries have max 9 bp).
- **Conclusion**: Because both tools require an exact contiguous 11-mer match ($k=11$) to initiate a seed hit, it is mathematically impossible for either tool to detect these 11 queries under $k=11$. The sensitivity limitation in this cell is purely driven by $k$-mer word-size thresholding.

#### Case B: 300 bp / 80% Identity (1 Miss in blastcpp: 199 vs 200)
- **Missed Query ID**: `sens_L300_ID80_R169_Minus` (Truth: `4056676..4056975`, span 300 bp).
- **Longest Exact Match**: 21 bp (plenty of seeds available).
- **Alignment Analysis**:
  - `blastcpp` did **not** fail to find the locus. Instead, due to multiple substitutions and an indel cluster, the 300 bp region was partitioned into two adjacent HSPs:
    - HSP 1 (top hit): `4056677..4056812` (span 136 bp, overlap = 45.3% of truth, bit score 149.2).
    - HSP 2: `4056820..4056975` (span 156 bp, overlap = 52.0% of truth, bit score 124.8).
  - Together, the two HSPs cover `4056677..4056975` (292 bp, 97.3% total coverage of the planted copy).
  - However, the benchmark evaluates the single highest-scoring HSP (`top_hits[qid]`). The top hit covered 45.3% (falling just below the 50.0% benchmark threshold).
  - In contrast, NCBI `blastn` bridged across the internal mismatch/gap cluster to produce a single merged 299 bp HSP (bit score 267.0).

#### Case C: 1000 bp / 80% Identity (5 Misses in blastcpp: 195 vs 200)
- **Missed Query IDs**: `sens_L1000_ID80_R015_Minus`, `R051_Minus`, `R075_Minus`, `R081_Minus`, `R115_Minus`.
- **Longest Exact Match Analysis**:
  - `R015_Minus`: 28 bp
  - `R051_Minus`: 37 bp
  - `R075_Minus`: 19 bp
  - `R081_Minus`: 20 bp
  - `R115_Minus`: 27 bp
  - In all 5 queries, longest exact match is $\ge 19$ bp (all well above $k=11$).
- **Alignment Analysis**:
  - `blastcpp` seeded and aligned each planted copy, but partitioned the 1000 bp sequence into 2 to 5 separate HSPs across the ~200 mutations and ~20 indels:
    - `R015_Minus`: Top HSP overlap $= 49.4\%$ (span 494 bp, bits 446.7); 2nd HSP overlap $= 54.4\%$ (bits 434.1). Total coverage: 81.0%.
    - `R051_Minus`: Top HSP overlap $= 49.9\%$ (span 499 bp, bits 475.6); other HSPs 27.1% and 24.6%. Total coverage: 100.0%.
    - `R075_Minus`: Top HSP overlap $= 33.9\%$ (span 339 bp, bits 287.1); split into 5 HSPs. Total coverage: 99.7%.
    - `R081_Minus`: Top HSP overlap $= 48.8\%$ (span 488 bp, bits 469.3); 2nd HSP overlap $= 50.0\%$ (bits 398.0). Total coverage: 99.5%.
    - `R115_Minus`: Top HSP overlap $= 49.2\%$ (span 492 bp, bits 487.3); split into 3 HSPs. Total coverage: 99.8%.
  - In all 5 cases, the query sequence was 81% to 100% recovered across multiple HSPs, but the single highest-scoring HSP alone covered 49.4%, 49.9%, 33.9%, 48.8%, and 49.2% (falling marginally short of the 50.0% cutoff).
  - The root cause of HSP partitioning is the combination of banded Gotoh DP width ($W=32$) and X-drop termination across dense mutation blocks. NCBI `blastn` employs wider heuristic bands and composite HSP chaining to emit single full-length alignments.

---

## 5. Architectural Differences Summary

1. **Seeding Strategy**: `blastcpp` employs exact contiguous $k$-mer direct addressing ($k=11$, SingleHit). NCBI BLAST+ supports two-hit window scanning and discontiguous seed templates (`dc-megablast`) that enhance sensitivity on divergent sequences.
2. **Ungapped X-Dropoff ($X_u=20$)**: In highly mutated regions with consecutive mismatches, ungapped extension terminates when the score drops by $X_u$ below the maximum seen.
3. **Banded Gapped Dynamic Programming ($W=32$)**: Gotoh banded DP is restricted to half-bandwidth $W=32$. When multiple indels accumulate a net diagonal displacement exceeding 32 bp, alignments terminate at the band edge.

---

## 6. See Also
- [`REPORT_VALIDATION.md`](REPORT_VALIDATION.md) – Per-HSP coordinate and bit-score concordance against NCBI BLAST+ on phage and bacterial genomes ($N=8$ significant hits).
- [`REPORT_CALIBRATION.md`](REPORT_CALIBRATION.md) – Karlin-Altschul E-value calibration and empirical false-positive validation.
- [`REPORT_BACKENDS.md`](REPORT_BACKENDS.md) – Multi-backend architecture and runtime benchmarking.
