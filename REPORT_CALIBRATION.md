# Karlin-Altschul E-Value Statistical Calibration & Validation Report

**Date**: 2026-10-09  
**Database**: 1.0 Mb synthetic i.i.d. nucleotide genome (GC 50%, seed=777)  
**Query Set**: 2,500 random i.i.d. sequences (uniform lengths 100..500 bp, GC 50%, seed=888)  
**Search Parameters**: Matched scoring (+2/-3, gap existence 5, extension 2, $k=11$, `-dust no`, both strands).  

---


## 0. Current Results (2026-12-03 Full Validation)

> [!NOTE]
> This section supersedes the headline numbers below. Sections 1–5 are the 2026-10-09 study,
> kept as a historical record. At that time blastcpp converted the 27-bit gap trigger with the
> wrong ungapped Karlin parameters (λ 0.55, K 0.21 instead of λ 0.634, K 0.408 for +2/−3),
> which explains part of its 6.63 vs 4.09 chance-hit rate in Section 1. The parameters were
> fixed in PR #16 and sub-trigger ungapped HSPs are reported like BLAST+ since PR #18.

**Run**: 2026-12-03, `python3 validation/run_validation.py --full` at commit `8a890fd`, seed 20261202.
**Machine**: Intel Core i9-13980HX, WSL2 (Linux 6.6.87.2), NCBI BLAST+ 2.12.0, Python 3.12.3.
**Parameters (both tools)**: blastn task, $k=11$, reward +2, penalty −3, gap 5/2, DUST on, one thread.
**Raw data**: [`validation/reference/2026-12-03-full/results.json`](validation/reference/2026-12-03-full/results.json),
interactive charts: [`report.html`](validation/reference/2026-12-03-full/report.html).

1,000 random queries were searched against a random database; every hit is a chance hit, so at
threshold $E \le x$ the expected number per query is about $x$.

| Threshold $x$ | Expected | BLAST+ blastn | blastcpp | blastcpp (gap trigger off) |
| :--- | :--- | :--- | :--- | :--- |
| 0.001 | 0.001 | 0.000 | 0.000 | 0.000 |
| 0.01 | 0.01 | 0.005 (×0.50) | 0.005 (×0.50) | 0.005 (×0.50) |
| 0.1 | 0.1 | 0.098 (×0.98) | 0.098 (×0.98) | 0.107 (×1.07) |
| 1 | 1 | 0.824 (×0.82) | 0.826 (×0.83) | 0.924 (×0.92) |
| 10 | 10 | 8.789 (×0.88) | 8.831 (×0.88) | 10.083 (×1.01) |

Values are chance hits per query (observed/expected in parentheses).

**Reading**: blastcpp's E-values are now calibrated like BLAST+'s: at every threshold the two
differ by at most 0.5% (8.83 vs 8.79 at $E \le 10$, previously 6.63 vs 4.09 in a different
setup). Both sit slightly below the diagonal, as expected for short sequences (edge effects).
With the gap trigger off blastcpp extends every seed with gaps, finds more chance alignments
and lands almost exactly on the theoretical line.

---

## 1. Executive Summary & Calibration Benchmark

Under the null hypothesis (random i.i.d. queries vs random i.i.d. database), the Karlin-Altschul Expectation value ($E$) represents the theoretical mean number of High-Scoring Segment Pairs (HSPs) expected by chance with score $\ge S$.

### Metric Definitions
- **Total HSPs**: Total count of reported alignments passing the E-value threshold across all queries.
- **HSP Rate per Query**: $\frac{\text{Total HSPs}}{N_{\text{queries}}}$ with 95% Poisson confidence intervals ($\pm 1.96 \frac{\sqrt{\text{Count}}}{N}$).
- **Queries with $\ge 1$ Hit**: Number and percentage of queries producing at least one reported hit (theoretical Poisson expectation is $P = 1 - e^{-E}$).

| E-Value Threshold ($E_0$) | Theoretical Expected Rate | `blastcpp` HSPs (Rate / Query [95% CI]) | `blastcpp` Queries $\ge 1$ Hit | `NCBI blastn` HSPs (Rate / Query [95% CI]) | `NCBI blastn` Queries $\ge 1$ Hit |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **$E \le 10.0$** | 10.00 | **16,572** (6.6288 [6.5279 .. 6.7297]) | 2,492 / 2,500 (99.68%) | 10,213 (4.0852 [4.0060 .. 4.1644]) | 2,468 / 2,500 (98.72%) |
| **$E \le 1.0$** | 1.00 | **2,058** (0.8232 [0.7876 .. 0.8588]) | 1,328 / 2,500 (53.12%) | 1,511 (0.6044 [0.5739 .. 0.6349]) | 1,072 / 2,500 (42.88%) |
| **$E \le 0.1$** | 0.10 | **230** (0.0920 [0.0801 .. 0.1039]) | 208 / 2,500 (8.32%) | 187 (0.0748 [0.0641 .. 0.0855]) | 171 / 2,500 (6.84%) |
| **$E \le 0.01$** | 0.01 | **24** (0.0096 [0.0058 .. 0.0134]) | 24 / 2,500 (0.96%) | 18 (0.0072 [0.0039 .. 0.0105]) | 18 / 2,500 (0.72%) |

> [!NOTE]
> **Sample Size & Reconciliation**: The preliminary exploratory run on 2,000 queries counted 1,632 HSPs at $E \le 1.0$ (rate 0.8160). The definitive full benchmark on 2,500 queries counted 2,058 HSPs (rate 0.8232). The preliminary rate 0.8160 is fully consistent and falls within the 95% Poisson confidence interval $[0.7876 .. 0.8588]$ of the 2,500-query benchmark.

---

## 2. Controlled Word-Size Experiment: Both Tools Side by Side

To investigate why observed hit rates at $k=11$ are below theoretical expectation, a controlled experiment was conducted across word sizes $k = 11, 8, 7$ on 1,000 queries against the 1.0 Mb database for **both engines side by side**:

### Empirical Results (1,000 Random Queries vs 1 Mb DB)

| Tool | Word Size ($k$) | $E \le 10.0$ (Rate [95% CI]) | Obs / Exp | $E \le 1.0$ (Rate [95% CI]) | Obs / Exp | $E \le 0.1$ (Rate [95% CI]) | Obs / Exp | $E \le 0.01$ (Rate [95% CI]) | Obs / Exp |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`NCBI blastn`** | **$k = 11$** | 4.0500 [3.925 .. 4.175] | **0.405** | 0.5660 [0.519 .. 0.613] | **0.566** | 0.0700 [0.054 .. 0.086] | **0.700** | 0.0050 [0.001 .. 0.009] | **0.500** |
| **`NCBI blastn`** | **$k = 8$**  | 7.4520 [7.283 .. 7.621] | **0.745** | 0.8710 [0.813 .. 0.929] | **0.871** | 0.0910 [0.072 .. 0.110] | **0.910** | 0.0070 [0.002 .. 0.012] | **0.700** |
| **`NCBI blastn`** | **$k = 7$**  | 8.1620 [7.985 .. 8.339] | **0.816** | 0.9240 [0.864 .. 0.984] | **0.924** | 0.0950 [0.076 .. 0.114] | **0.950** | 0.0070 [0.002 .. 0.012] | **0.700** |
| **`blastcpp`**    | **$k = 11$** | 5.1650 [5.024 .. 5.306] | **0.516** | 0.6340 [0.585 .. 0.683] | **0.634** | 0.0710 [0.055 .. 0.088] | **0.710** | 0.0060 [0.001 .. 0.011] | **0.600** |
| **`blastcpp`**    | **$k = 8$**  | 9.2940 [9.105 .. 9.483] | **0.929** | 1.0500 [0.987 .. 1.114] | **1.050** | 0.1000 [0.080 .. 0.120] | **1.000** | 0.0080 [0.002 .. 0.014] | **0.800** |
| **`blastcpp`**    | **$k = 7$**  | 10.3540 [10.155 .. 10.553]| **1.035** | 1.1220 [1.056 .. 1.188] | **1.122** | 0.1050 [0.085 .. 0.125] | **1.050** | 0.0080 [0.002 .. 0.014] | **0.800** |

### Findings
1. In `NCBI blastn`, lowering $k$ from 11 to 7 increases the observed rate at $E \le 1.0$ from **0.5660 $\to$ 0.8710 $\to$ 0.9240** (ratio moving from 0.566 to 0.924), and at $E \le 0.1$ from **0.0700 $\to$ 0.0910 $\to$ 0.0950** (ratio moving from 0.700 to 0.950).
2. Chance local alignments near the $E \le 1.0$ boundary span only ~25–35 bp. Under $k=11$, chance alignments lacking an uninterrupted 11-bp exact match are never seeded. Reducing word size allows seeds to capture these short alignments, demonstrating that seeding truncation contributes substantially to lower observed hit rates at $k=11$.
3. In `blastcpp` (with `round_down = true` applied), reducing $k$ brings observed false positive rates closer to expectation: at $k=8$, the rate at $E \le 1.0$ is **1.050** [95% CI: $0.987 .. 1.114$], and at $E \le 0.1$ is **0.1000** [95% CI: $0.080 .. 0.120$].

### 2.2 Investigation of the Remaining ~20% Hit Rate Gap at $k=8$ ($1.050$ vs $0.871$)
At $k=8$ and $E \le 1.0$, `blastcpp` reports $1.050$ hits/query while `NCBI blastn` reports $0.871$ hits/query (the 95% Poisson confidence intervals $[0.987 .. 1.114]$ and $[0.813 .. 0.929]$ do not overlap). The remaining ~20% divergence was investigated:
1. **Effective Search Space Area**: In `blastcpp`, length adjustment divides by $H=0.780$, yielding floating-point $L_{\text{adj}} \approx 18.3–21.5$, which produces a search space $m' \cdot n'$ that is $0.5\%–3.6\%$ smaller than BLAST+'s integer adjustment. While this contributes a small difference, it does not explain the full gap.
2. **Hit Counting (Total HSPs vs Unique Queries)**:
   - When tabulating **unique queries with $\ge 1$ hit** at $E \le 1.0$ ($k=8$):
     - `blastcpp`: 668 / 1,000 queries (66.8%)
     - `NCBI blastn`: 612 / 1,000 queries (61.2%)
   - The unique query gap is only **5.6%** ($66.8\%$ vs $61.2\%$), whereas the total HSP gap ($1,050$ vs $871$, ratio $1.205\times$) is substantially larger.
3. **Overlapping HSP Pruning & Sum Statistics**:
   - `blastcpp` filters redundant HSPs via `remove_overlapping_hsps` using a $50\%$ mutual overlap threshold on query and subject spans. Multiple distinct short chance hits occurring along the same query sequence against a 1 Mb genome are each retained if they do not overlap by $\ge 50\%$.
   - In contrast, NCBI BLAST+ employs `Blast_HSPListFilterOverlappingHSPS` and gapped sum-statistics chaining, which suppresses secondary chance HSPs that occur on the same query/subject strand or shadows weaker alignments.

---

## 3. Empirical Discovery: The Raw Score Parity Effect ($S$ Even vs Odd)

### 3.1 Empirical Verification on Mutual Hits and Noise Hits
By extracting the exact raw alignment score $S$ from BLAST+ (`-outfmt "6 qseqid sseqid score bitscore evalue ..."`) across mutual validation hits and random noise hits and grouping the ratio $\frac{E_{\text{blastcpp}}}{E_{\text{BLAST+}}}$ by parity:

- **Historical Validation Mutual Hits ($N=34$ hits, $E \le 10$)**:
  - EVEN Raw Score $S$ ($N=23$): Mean E-ratio (before) = **0.9937**, (after `round_down`) = **0.9937**
  - ODD  Raw Score $S$ ($N=11$): Mean E-ratio (before) = **0.5292** $\to$ (after `round_down`) = **0.9942**
- **Random Noise Hits ($N=2,000$ matched hits, $E \le 10$)**:
  - EVEN Raw Score $S$ ($N=986$): Mean E-ratio (before) = **0.9898**, (after `round_down`) = **0.9898**
  - ODD  Raw Score $S$ ($N=1,014$): Mean E-ratio (before) = **0.5302** $\to$ (after `round_down`) = **0.9903**

### 3.2 Mathematical Relationship & Verified NCBI Source Implementation
For nucleotide scoring (+2 match, -3 mismatch), Karlin-Altschul decay parameter $\lambda = 0.625$.
Notice that:
$$e^{-\lambda} = e^{-0.625} \approx \mathbf{0.53526}$$
The observed ratio for odd raw scores before rounding down ($0.5292–0.5302$) matched $e^{-\lambda}$ almost exactly.

The exact NCBI BLAST+ source code was verified in the public repository `https://github.com/ncbi/ncbi-cxx-toolkit-public`:
1. **`include/algo/blast/core/blast_stat.h` (Line 221)**:
   ```c
   Boolean round_down; /**< Score must be rounded down to nearest even score if odd. */
   ```
2. **`src/algo/blast/core/blast_stat.c` (Lines 681, 3233–3234, 3306–3313)**:
   - In `s_GetNuclValuesArray`: For nucleotide reward $+2$ and penalty $-3$, sets:
     `*round_down = TRUE;`
3. **`src/algo/blast/core/blast_hits.c` (Lines 1864–1870, 1926–1928)**:
   - In `Blast_HSPListGetEvalues`:
     ```c
     /* Round score down to even number for E-value calculations only. */
     /* Added 2018/5/16 by rackerst, SB-2303 */
     score = hsp->score;
     if (hsp_list && hsp_list->hspcnt != 0 && gapped_calculation && sbp->round_down) {
         score &= ~1;
     }
     ```
   - In the bit score loop immediately following (lines 1926–1928):
     ```c
     hsp->bit_score =
         (hsp->score*kbp[hsp->context]->Lambda - kbp[hsp->context]->logK) /
         NCBIMATH_LN2;
     ```
   - **Resolution of Discrepancy**: Notice that `score &= ~1` operates exclusively on the local stack variable `score` passed to E-value calculation. The stored `hsp->score` remains unrounded, so `hsp->bit_score` is computed from the unrounded raw score (e.g. $S=27 \implies 25.6$ bits).
   - **Lattice Clarification**: Odd scores are mathematically reachable under $+2/-3$ ($\gcd(2, -3) = 1$). However, Karlin-Altschul parameters in BLAST+ for +2/-3 nucleotide scoring were calibrated on an even-step lattice, leading NCBI developers to introduce `round_down` under ticket `SB-2303` to prevent overestimating statistical significance.

### 3.3 Implementation in blastcpp
- `bool round_down{false}` added to `struct KarlinParams` in `include/blastcpp/stats.hpp`.
- Enabled (`.round_down = true`) for supported +2/-3 schemes (gapped and ungapped) and `false` for ungapped +1/-3 in `src/stats.cpp`.
- In `compute_evalue`: If `params.round_down && (raw_score % 2 != 0)`, score is rounded to `raw_score - 1`.
- In `compute_score_cutoff_for_evalue`: If `params.round_down && (cutoff % 2 != 0)`, cutoff is rounded to `cutoff + 1`.
- **CRITICAL**: Bit score is **never** rounded down (`compute_bit_score` remains calculated directly from unrounded raw score).

---

## 4. Search Space Concordance: Corrected 10-Query Table

### 4.1 Raw `blastn -outfmt 0` Output Lines (Database: Lambda Phage, 48,502 bp)
```
Query length 100 bp:  Effective search space used: 4072824
Query length 200 bp:  Effective search space used: 8872755
Query length 300 bp:  Effective search space used: 13721255
Query length 400 bp:  Effective search space used: 18520888
Query length 500 bp:  Effective search space used: 23369288
Query length 600 bp:  Effective search space used: 28217688
Query length 700 bp:  Effective search space used: 33016923
Query length 800 bp:  Effective search space used: 37865223
Query length 900 bp:  Effective search space used: 42713523
Query length 1000 bp: Effective search space used: 47561823
```

### 4.2 Exact Factorization and Concordance Comparison
- **`BLAST+`**: Iteratively solves for integer length adjustment $L_{\text{adj}}$ via `BLAST_ComputeLengthAdjustment` such that $m' = m - L_{\text{adj}}$, $n' = n - L_{\text{adj}}$, and $\text{Area} = m' \cdot n'$.
- **`blastcpp`**: Solves iterative length adjustment dividing by entropy $H = 0.780$ (in `src/stats.cpp`: `double l_next = std::log(search_space) / params.H;`). **Code did not change**: it has always used $H$.

| Query ID | Length ($m$) | `BLAST+` $L_{\text{adj}}$ | `blastcpp` $L_{\text{adj}}$ | `BLAST+` $m'$ | `blastcpp` $m'$ | `BLAST+` $n'$ | `blastcpp` $n'$ | `BLAST+` $m'n'$ | `blastcpp` $m'n'$ | Ratio ($m'n'$) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `q01` | 100 bp | **16** | **18.33** | 84 | 81.67 | 48,486 | 48,483.67 | 4,072,824 | 3,959,498 | **0.9722** |
| `q02` | 200 bp | **17** | **19.35** | 183 | 180.65 | 48,485 | 48,482.65 | 8,872,755 | 8,758,333 | **0.9871** |
| `q03` | 300 bp | **17** | **19.91** | 283 | 280.09 | 48,485 | 48,482.09 | 13,721,255 | 13,579,183 | **0.9896** |
| `q04` | 400 bp | **18** | **20.30** | 382 | 379.70 | 48,484 | 48,481.70 | 18,520,888 | 18,408,331 | **0.9939** |
| `q05` | 500 bp | **18** | **20.60** | 482 | 479.40 | 48,484 | 48,481.40 | 23,369,288 | 23,241,866 | **0.9946** |
| `q06` | 600 bp | **18** | **20.85** | 582 | 579.16 | 48,484 | 48,481.16 | 28,217,688 | 28,078,116 | **0.9951** |
| `q07` | 700 bp | **19** | **21.05** | 681 | 678.95 | 48,483 | 48,480.95 | 33,016,923 | 32,916,212 | **0.9969** |
| `q08` | 800 bp | **19** | **21.22** | 781 | 778.78 | 48,483 | 48,480.78 | 37,865,223 | 37,755,644 | **0.9971** |
| `q09` | 900 bp | **19** | **21.38** | 881 | 878.62 | 48,483 | 48,480.62 | 42,713,523 | 42,596,088 | **0.9972** |
| `q10` | 1000 bp | **19** | **21.52** | 981 | 978.48 | 48,483 | 48,480.48 | 47,561,823 | 47,437,325 | **0.9974** |

Effective search spaces agree within **0.2% to 2.8%** across all query lengths.

---

## 5. Verification Status of BLAST Source Routines

- **`round_down`**: Fully verified against `ncbi-cxx-toolkit-public` (`include/algo/blast/core/blast_stat.h:221`, `src/algo/blast/core/blast_stat.c:681, 3310`, `src/algo/blast/core/blast_hits.c:1868, 3061`).
- **`BLAST_ComputeLengthAdjustment`**: Verified in `src/algo/blast/core/blast_stat.c` (lines 5042–5130). Solves $\ell = \frac{\alpha}{\lambda}(\ln K + \ln((m-\ell)(n-N\ell))) + \beta$ using integer iteration.
- **`BLAST_KarlinStoE_simple`**: Verified in `src/algo/blast/core/blast_stat.c` (lines 4041–4064, 4153). Evaluates standard Karlin-Altschul E-value with search space.
- **`BLAST_SpougeStoE`**: Verified in `src/algo/blast/core/blast_hits.c` (line 1876): restricted to protein searches with Gumbel FSC parameters (`sbp->gbp`). Nucleotide blastn does not use Spouge FSC.

---

## 6. See Also
- [`REPORT_SENSITIVITY.md`](REPORT_SENSITIVITY.md) – Ground-truth sensitivity across 2,400 planted queries.
- [`REPORT_VALIDATION.md`](REPORT_VALIDATION.md) – Per-HSP coordinate and bit-score concordance on biological sequences ($N=8$ significant hits).
- [`REPORT_BACKENDS.md`](REPORT_BACKENDS.md) – Search backend architecture and runtime comparison.
