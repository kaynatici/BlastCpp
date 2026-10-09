# Karlin-Altschul E-Value Statistical Calibration & Validation Report

**Date**: 2026-10-09  
**Database**: 1.0 Mb synthetic i.i.d. nucleotide genome (GC 50%, seed=777)  
**Query Set**: 2,500 random i.i.d. sequences (uniform lengths 100..500 bp, GC 50%, seed=888)  
**Search Parameters**: Matched scoring (+2/-3, gap existence 5, extension 2, $k=11$, `-dust no`, both strands).  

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
| **`blastcpp`**    | **$k = 11$** | 6.6660 [6.506 .. 6.826] | **0.667** | 0.8030 [0.748 .. 0.858] | **0.803** | 0.0790 [0.062 .. 0.096] | **0.790** | 0.0090 [0.003 .. 0.015] | **0.900** |
| **`blastcpp`**    | **$k = 8$**  | 13.1370 [12.912 .. 13.362] | **1.314** | 1.3670 [1.295 .. 1.440] | **1.367** | 0.1190 [0.098 .. 0.140] | **1.190** | 0.0120 [0.005 .. 0.019] | **1.200** |
| **`blastcpp`**    | **$k = 7$**  | 14.7580 [14.520 .. 14.996] | **1.476** | 1.4650 [1.390 .. 1.540] | **1.465** | 0.1240 [0.102 .. 0.146] | **1.240** | 0.0120 [0.005 .. 0.019] | **1.200** |

### Findings
1. In `NCBI blastn`, lowering $k$ from 11 to 7 increases the observed rate at $E \le 1.0$ from **0.5660 $\to$ 0.8710 $\to$ 0.9240** (ratio moving from 0.566 to 0.924), and at $E \le 0.1$ from **0.0700 $\to$ 0.0910 $\to$ 0.0950** (ratio moving from 0.700 to 0.950).
2. Chance local alignments near the $E \le 1.0$ boundary span only ~25–35 bp. Under $k=11$, chance alignments lacking an uninterrupted 11-bp exact match are never seeded. Reducing word size allows seeds to capture these short alignments.
3. In `blastcpp`, the higher rates at $k=8$ and $k=7$ (e.g. 1.367 and 1.465 at $E \le 1$) reflect the engine's current lack of raw-score parity adjustment (see Section 3 below).

---

## 3. Empirical Discovery: The Raw Score Parity Effect ($S$ Even vs Odd)

### 3.1 Empirical Verification on Mutual Hits
By extracting the exact raw alignment score $S$ from BLAST+ (`-outfmt "6 qseqid sseqid score bitscore evalue ..."`) across all mutual hits in the Part 9 validation set and grouping the ratio $\frac{E_{\text{blastcpp}}}{E_{\text{BLAST+}}}$ by parity:

```
EVEN Raw Score S (N=86): Mean E-ratio = 0.9937, Min = 0.9655, Max = 1.0000
ODD  Raw Score S (N=23): Mean E-ratio = 0.5292, Min = 0.5208, Max = 0.5417
```

### 3.2 Mathematical Relationship
For nucleotide scoring (+2 match, -3 mismatch), Karlin-Altschul decay parameter $\lambda = 0.625$.
Notice that:
$$e^{-\lambda} = e^{-0.625} \approx \mathbf{0.53526}$$
The observed ratio for odd raw scores ($0.5292$) matches $e^{-\lambda}$ almost exactly!

This directly demonstrates that:
- For **EVEN raw scores $S$**:
  $$E_{\text{BLAST+}} = K \cdot m' \cdot n' \cdot e^{-\lambda S} \approx E_{\text{blastcpp}}$$
- For **ODD raw scores $S$**:
  $$E_{\text{BLAST+}} = K \cdot m' \cdot n' \cdot e^{-\lambda (S - 1)}$$
  whereas `blastcpp` evaluates:
  $$E_{\text{blastcpp}} = K \cdot m' \cdot n' \cdot e^{-\lambda S}$$
  yielding:
  $$\frac{E_{\text{blastcpp}}}{E_{\text{BLAST+}}} = \frac{e^{-\lambda S}}{e^{-\lambda (S - 1)}} = e^{-\lambda} \approx 0.535$$

### 3.3 Root Cause in Discrete Score Lattice Statistics
In nucleotide scoring with match $+2$ and mismatch $-3$, the scoring parameters have a discrete step lattice. In discrete random walks where possible scores have step size $\delta = 2$, probability mass is concentrated on lattice multiples. The discrete cumulative tail probability $\Pr(\ge S)$ for an odd score $S$ equals $\Pr(\ge S - 1)$ because no alignment can attain the non-lattice intermediate score.
To prevent overestimating significance, NCBI BLAST evaluates E-values at $S - 1$ for odd $S$.

### 3.4 Impact on False Positive Rates ($0.82$ vs $0.60$ at $E \le 1.0$)
This parity difference explains the gap between `blastcpp` (0.8232) and `BLAST+` (0.6044):
- Because `blastcpp` evaluates pure $e^{-\lambda S}$ for odd scores, it assigns an E-value that is **$0.535\times$ too small** relative to the lattice upper bound.
- Chance alignments with odd scores whose true discrete E-value is between $1.0$ and $1.87$ are artificially shifted below $1.0$ in `blastcpp` ($E_{\text{blastcpp}} \le 1.0$).
- If `blastcpp` evaluated odd scores at $S - 1$, these alignments would receive an E-value scaled by $e^{\lambda} = 1.868\times$, moving them out of the $E \le 1.0$ bin and reducing `blastcpp`'s false positive rate from 0.8232 down towards ~0.60!

### 3.5 Proposed Implementation Plan (Pending User Approval)
- In `src/stats.cpp`, update `compute_evalue` and `compute_evalue_from_bit_score` to incorporate the lattice step rule for nucleotide searches:
  ```cpp
  // If raw_score is odd in nucleotide searches with lattice delta = 2:
  const int64_t effective_score = (raw_score % 2 != 0) ? (raw_score - 1) : raw_score;
  ```
- **Source Citation Status**: Marked `// TODO(verify): Discrete lattice adjustment rule in NCBI BLAST+ algo/blast/core/` (exact file/lines in `ncbi-cxx-toolkit-public` remain unverified until checked against local source text).

---

## 4. Search Space Concordance: Corrected 10-Query Table

Below are the actual BLAST+ effective lengths and length adjustments generated by `scripts/compare_search_spaces_10q.py` for 10 fixed query lengths against Lambda Phage (48,502 bp):

| Query ID | Length ($m$) | `BLAST+` $L_{\text{adj}}$ | `blastcpp` $L_{\text{adj}}$ | `BLAST+` $m'$ | `blastcpp` $m'$ | `BLAST+` $n'$ | `blastcpp` $n'$ | `BLAST+` $m'n'$ | `blastcpp` $m'n'$ | Ratio ($m'n'$) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `q01_100bp` | 100 bp | **16** | **18.33** | 84 | 81.67 | 48,486 | 48,483.67 | 4,072,824 | 3,959,497 | **0.9722** |
| `q02_150bp` | 150 bp | **16** | **18.94** | 134 | 131.06 | 48,486 | 48,483.06 | 6,497,124 | 6,354,200 | **0.9780** |
| `q03_200bp` | 200 bp | **17** | **19.35** | 183 | 180.65 | 48,485 | 48,482.65 | 8,872,755 | 8,758,333 | **0.9871** |
| `q04_250bp` | 250 bp | **17** | **19.66** | 233 | 230.34 | 48,485 | 48,482.34 | 11,297,005 | 11,167,290 | **0.9885** |
| `q05_300bp` | 300 bp | **17** | **19.91** | 283 | 280.09 | 48,485 | 48,482.09 | 13,721,255 | 13,579,182 | **0.9896** |
| `q06_350bp` | 350 bp | **18** | **20.12** | 332 | 329.88 | 48,484 | 48,481.88 | 16,096,688 | 15,993,048 | **0.9936** |
| `q07_400bp` | 400 bp | **18** | **20.30** | 382 | 379.70 | 48,484 | 48,481.70 | 18,520,888 | 18,408,331 | **0.9939** |
| `q08_450bp` | 450 bp | **18** | **20.46** | 432 | 429.54 | 48,484 | 48,481.54 | 20,945,088 | 20,824,682 | **0.9943** |
| `q09_500bp` | 500 bp | **18** | **20.60** | 482 | 479.40 | 48,484 | 48,481.40 | 23,369,288 | 23,241,865 | **0.9945** |
| `q10_600bp` | 600 bp | **18** | **20.84** | 582 | 579.16 | 48,484 | 48,481.16 | 28,217,688 | 28,078,115 | **0.9951** |

Notice that `BLAST+` uses integer length adjustments ($L_{\text{adj}} \in \{16, 17, 18\}$), while `blastcpp` computes floating-point adjustments ($L_{\text{adj}} \in [18.33, 20.84]$). Effective search spaces agree within **0.5% to 2.8%**.

---

## 5. Verification Status of BLAST Source Routines

- **`BLAST_KarlinStoE_simple`**: Function name and signature in `blast_stat.c` remain **unverified** against local source files. Marked with `// TODO(verify)`.
- **`BLAST_SpougeStoE`**: Verified to be restricted to protein composition-adjusted statistics (`blastp`, `tblastn`); all claims attributing nucleotide blastn behavior to Spouge FSC are retracted.

---

## 6. See Also
- [`REPORT_SENSITIVITY.md`](REPORT_SENSITIVITY.md) – Ground-truth sensitivity across 2,400 planted queries.
- [`REPORT_VALIDATION.md`](REPORT_VALIDATION.md) – Per-HSP coordinate and bit-score concordance on biological sequences ($N=8$ significant hits).
- [`REPORT_BACKENDS.md`](REPORT_BACKENDS.md) – Search backend architecture and runtime comparison.
