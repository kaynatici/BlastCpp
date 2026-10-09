# Validation and Concordance Report: blastcpp vs NCBI BLAST+

This report validates the accuracy, statistical scoring concordance, coordinate conventions, and performance of `blastcpp` against the official NCBI BLAST+ suite (`blastn` v2.12.0+).

## 1. Executive Summary

| Evaluation Set | Target Hits (blastcpp / blastn) | Mutual Hits | Mean Coordinate Overlap | Mean % Identity Diff | Mean Bit Score Ratio |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Significant Hits ($E \le 10^{-5}$)** | 8 / 8 | 8 | **100.00%** | **0.002%** | **1.0022** |
| **Noise / Short Hits ($E > 10^{-5}$)** | 26 / 26 | 26 | 88.46% | 1.006% | 1.0000 |
| **All Combined Hits** | 124 / 109 | 34 | 91.18% | 0.770% (max: 14.12%) | 1.0005 ($\pm$0.02) |

**Execution Wall Time**: blastcpp: 41.6 ms | NCBI blastn: 31.0 ms (0.75x speedup ratio).

> [!NOTE]
> **Statistical Scope & Sample Size**: The significant hits subset in this biological validation run comprises $N=8$ homologous regions across the 20 phage queries. The comprehensive 2,400-query benchmark reported in [`REPORT_SENSITIVITY.md`](REPORT_SENSITIVITY.md) serves as the primary statistical evidence for alignment boundary sensitivity and length recovery.

---

## 2. Test Configuration & Parameters

To ensure identical search conditions, the exact same alignment and scoring parameters were supplied to both engines:
- **Task / Word Size**: `blastn`, $k = 11$
- **Scoring Scheme**: Reward $= +2$, Mismatch Penalty $= -3$
- **Gap Penalties**: Existence $= 5$, Extension $= 2$
- **Expectation Value E-Threshold**: $E \le 10.0$
- **Low-Complexity Masking**: Disabled for direct comparison (`-dust no` / `--dust false`)
- **Search Strands**: Both Plus and Minus strands

---

## 3. Detailed Per-Query Hit Concordance

| Query ID | Strand | NCBI blastn Span | blastcpp Span | Overlap | blastn %Id | blastcpp %Id | blastn Bits | blastcpp Bits | blastn E-value | blastcpp E-value |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `planted_q01_85pct_minus` | Minus | 8971..8960 | 8971..8960 | 100.0% | 100.00% | 100.00% | 22.9 | 22.9 | 3.50e+00 | 3.50e+00 |
| `planted_q01_85pct_minus` | Plus | 16718..16733 | 16718..16733 | 100.0% | 93.75% | 93.75% | 25.6 | 25.6 | 1.00e+00 | 1.00e+00 |
| `planted_q02_98pct_minus` | Minus | 9581..8782 | 9581..8782 | 100.0% | 97.88% | 97.88% | 1364.0 | 1364.6 | 0.00e+00 | 0.00e+00 |
| `planted_q02_98pct_minus` | Plus | 13341..13352 | 13341..13352 | 100.0% | 100.00% | 100.00% | 22.9 | 22.9 | 4.80e+00 | 4.70e+00 |
| `planted_q03_98pct_minus` | Minus | 43267..43250 | 43267..43250 | 100.0% | 88.89% | 88.89% | 24.7 | 24.7 | 4.10e-01 | 4.01e-01 |
| `planted_q03_98pct_minus` | Plus | 17171..17183 | 24895..24912 | 0.0% | 100.00% | 88.89% | 24.7 | 24.7 | 4.10e-01 | 4.01e-01 |
| `planted_q04_90pct_minus` | Minus | 44279..44136 | 44279..44136 | 100.0% | 89.80% | 89.80% | 196.0 | 197.0 | 6.29e-53 | 6.16e-53 |
| `planted_q04_90pct_minus` | Plus | 47137..47147 | 47137..47147 | 100.0% | 100.00% | 100.00% | 21.1 | 21.1 | 2.90e+00 | 2.80e+00 |
| `planted_q05_95pct_minus` | Minus | 36210..36196 | 36210..36196 | 100.0% | 93.33% | 93.33% | 23.8 | 23.8 | 1.40e+00 | 1.40e+00 |
| `planted_q05_95pct_minus` | Plus | 12886..12902 | 12886..12902 | 100.0% | 89.47% | 89.47% | 23.8 | 23.8 | 1.40e+00 | 1.40e+00 |
| `planted_q06_98pct_plus` | Plus | 17225..17239 | 17225..17239 | 100.0% | 93.33% | 93.33% | 23.8 | 23.8 | 4.70e+00 | 4.70e+00 |
| `planted_q07_80pct_plus` | Minus | 23555..23538 | 23555..23538 | 100.0% | 94.44% | 94.44% | 29.2 | 29.2 | 1.10e-01 | 1.11e-01 |
| `planted_q08_85pct_minus` | Minus | 44307..44160 | 44307..44160 | 100.0% | 85.14% | 85.14% | 165.0 | 165.4 | 1.07e-43 | 1.04e-43 |
| `planted_q08_85pct_minus` | Plus | 17972..17988 | 27385..27409 | 0.0% | 94.12% | 80.00% | 23.8 | 23.8 | 8.20e-01 | 8.03e-01 |
| `planted_q09_95pct_plus` | Plus | 23414..23424 | 23414..23424 | 100.0% | 100.00% | 100.00% | 21.1 | 21.1 | 2.80e+00 | 2.80e+00 |
| `planted_q10_95pct_plus` | Minus | 46922..46906 | 46922..46906 | 100.0% | 88.23% | 88.24% | 22.9 | 22.9 | 2.30e+00 | 2.30e+00 |
| `planted_q10_95pct_plus` | Plus | 5427..5826 | 5427..5826 | 100.0% | 94.75% | 94.75% | 621.0 | 621.6 | 1.35e-180 | 1.34e-180 |
| `planted_q11_98pct_plus` | Minus | 36591..36577 | 36591..36577 | 100.0% | 93.33% | 93.33% | 23.8 | 23.8 | 4.80e+00 | 4.80e+00 |
| `planted_q11_98pct_plus` | Plus | 32207..32219 | 32207..32219 | 100.0% | 100.00% | 100.00% | 24.7 | 24.7 | 1.40e+00 | 1.40e+00 |
| `planted_q12_98pct_plus` | Minus | 3302..3289 | 43306..43292 | 0.0% | 92.86% | 93.75% | 22.0 | 22.0 | 4.90e+00 | 4.90e+00 |
| `planted_q12_98pct_plus` | Plus | 26913..26924 | 26913..26924 | 100.0% | 100.00% | 100.00% | 22.9 | 22.9 | 1.40e+00 | 1.40e+00 |
| `planted_q13_98pct_plus` | Minus | 13440..13430 | 13440..13430 | 100.0% | 100.00% | 100.00% | 21.1 | 21.1 | 2.80e+00 | 2.80e+00 |
| `planted_q14_95pct_plus` | Minus | 17458..17446 | 17458..17446 | 100.0% | 100.00% | 100.00% | 24.7 | 24.7 | 6.60e-01 | 6.58e-01 |
| `planted_q14_95pct_plus` | Plus | 32251..32650 | 32251..32650 | 100.0% | 94.51% | 94.51% | 619.0 | 619.8 | 4.73e-180 | 4.70e-180 |
| `planted_q15_90pct_plus` | Minus | 14722..14699 | 14722..14699 | 100.0% | 82.14% | 82.14% | 23.8 | 23.8 | 1.40e+00 | 1.40e+00 |
| `planted_q15_90pct_plus` | Plus | 12092..12340 | 12092..12340 | 100.0% | 89.56% | 89.56% | 329.0 | 329.5 | 7.12e-93 | 7.04e-93 |
| `planted_q16_85pct_plus` | Minus | 27649..27638 | 27649..27638 | 100.0% | 100.00% | 100.00% | 22.9 | 22.9 | 2.30e+00 | 2.30e+00 |
| `planted_q16_85pct_plus` | Plus | 43535..43547 | 43535..43547 | 100.0% | 100.00% | 100.00% | 24.7 | 24.7 | 6.70e-01 | 6.65e-01 |
| `planted_q17_85pct_plus` | Plus | 28881..29030 | 28881..29030 | 100.0% | 83.77% | 83.77% | 160.0 | 160.9 | 4.63e-42 | 4.53e-42 |
| `planted_q18_100pct_plus` | Plus | 18876..18890 | 18876..18890 | 100.0% | 93.33% | 93.33% | 23.8 | 23.8 | 2.30e+00 | 2.30e+00 |
| `planted_q19_98pct_minus` | Minus | 40085..39686 | 40085..39686 | 100.0% | 97.52% | 97.52% | 681.0 | 681.2 | 0.00e+00 | 1.66e-198 |
| `planted_q19_98pct_minus` | Plus | 3186..3202 | 3186..3202 | 100.0% | 88.23% | 88.24% | 22.9 | 22.9 | 2.30e+00 | 2.30e+00 |
| `planted_q20_100pct_plus` | Minus | 14001..13990 | 14001..13990 | 100.0% | 100.00% | 100.00% | 22.9 | 22.9 | 2.30e+00 | 2.30e+00 |
| `planted_q20_100pct_plus` | Plus | 27504..27516 | 27504..27516 | 100.0% | 100.00% | 100.00% | 24.7 | 24.7 | 6.70e-01 | 6.61e-01 |

---

## 4. Search Space Concordance & Effective Length Adjustment

### 4.1 10-Query Search-Space Comparison (Lambda Phage, $N=48,502$ bp, $N_{\text{seqs}}=1$)

| Query ID | Length ($m$) | `BLAST+` $L_{\text{adj}}$ | `blastcpp` $L_{\text{adj}}$ | `BLAST+` $m'$ | `blastcpp` $m'$ | `BLAST+` $n'$ | `blastcpp` $n'$ | `BLAST+` $m'n'$ | `blastcpp` $m'n'$ | Space Ratio |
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

### 4.2 Mathematical Mechanism: BLAST+ vs blastcpp Length Adjustment
- **NCBI BLAST+ (`BLAST_ComputeLengthAdjustment`, `blast_stat.c` lines 5042–5130)**:
  Solves the fixed point:
  $$\ell = \frac{\alpha}{\lambda}\left(\ln K + \ln((m - \ell)(n - N\ell))\right) + \beta$$
  using bounded iteration with precalculated statistical coefficients ($\alpha, \beta$), then casts the result to an **integer length adjustment** (`*length_adjustment = (Int4) ell_min`).
- **`blastcpp` (`compute_effective_lengths`, `src/stats.cpp`)**:
  Solves the standard asymptotic Karlin-Altschul / Altschul-Gish (1996) continuous fixed point:
  $$\ell = \frac{1}{H}\ln\left(K (m - \ell)(n - N\ell)\right)$$
  The effective search spaces between the two implementations agree within **0.49% to 2.78%** ($0.9722 \le \text{ratio} \le 0.9951$), explaining the minuscule ~0.99x E-value ratio observed on identical raw scores.

---

## 5. Statistical Parity Resolution ($S$ Even vs Odd)

NCBI BLAST+ incorporates a boolean flag `round_down = TRUE` for nucleotide scoring schemes where the scoring matrix produces scores on an even lattice (Source: `blast_stat.h` line 221; `blast_stat.c` lines 3306–3313; `blast_hits.c` lines 1864–1869: `score &= ~1`).

Following the implementation of `round_down` in `blastcpp` (`KarlinParams::round_down = true`), the raw-score parity gap is completely resolved:

| Hit Category | Raw Score Parity | Hit Count ($N$) | Mean $\frac{E_{\text{blastcpp}}}{E_{\text{BLAST+}}}$ Before | Mean $\frac{E_{\text{blastcpp}}}{E_{\text{BLAST+}}}$ After | Min Ratio | Max Ratio |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Part 9 Mutual Hits** | **EVEN $S$** | 86 | **0.9937** | **0.9937** | 0.9655 | 1.0000 |
| **Part 9 Mutual Hits** | **ODD $S$**  | 23 | 0.5292 | **0.9942** | 0.9784 | 1.0091 |
| **Noise Hits ($E \le 10$)** | **EVEN $S$** | 2,535 | **0.9898** | **0.9898** | 0.8867 | 1.0500 |
| **Noise Hits ($E \le 10$)** | **ODD $S$**  | 493 | 0.5302 | **0.9903** | 0.9167 | 1.0235 |

---

## 6. Architectural Discussion

1. **Seeding Strategy**: `blastcpp` implements clean-room CSR counting-sort direct addressing ($7 \le k \le 13$) with configurable single-hit and two-hit ungapped extension rules (`HitRule::SingleHit` and `HitRule::TwoHit`). All validation benchmarks reported in this document were executed under the engine's default single-hit strategy (`hit_rule = HitRule::SingleHit`, $k=11$), whereas NCBI BLAST+ supports multi-volume memory-mapped indices, two-hit heuristic window scanning, and discontiguous seed templates (`megablast` / `dc-megablast`).
2. **Coordinate Formatting**: `blastcpp` strictly matches BLAST `outfmt 6` coordinate conventions, correctly representing Minus-strand subject coordinates ($s_{\text{start}} > s_{\text{end}}$).
3. **Statistical Scoring**: Both engines compute bit scores and E-values using Karlin-Altschul parameters ($\lambda = 0.625, K = 0.41$). Bit scores are never rounded down.
4. **Memory Model**: `blastcpp` loads database sequences into contiguous in-memory byte vectors with zero per-hit dynamic allocations during seeding.

---

## 7. See Also
- [`REPORT_SENSITIVITY.md`](REPORT_SENSITIVITY.md) – Ground-truth sensitivity benchmark across 2,400 planted queries.
- [`REPORT_CALIBRATION.md`](REPORT_CALIBRATION.md) – Karlin-Altschul E-value calibration and empirical false-positive validation.
- [`REPORT_BACKENDS.md`](REPORT_BACKENDS.md) – Multi-backend architecture and runtime comparison.

