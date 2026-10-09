# Validation and Concordance Report: blastcpp vs NCBI BLAST+

This report validates the accuracy, statistical scoring concordance, coordinate conventions, and performance of `blastcpp` against the official NCBI BLAST+ suite (`blastn` v2.12.0+).

## 1. Executive Summary

| Evaluation Set | Target Hits (blastcpp / blastn) | Mutual Hits | Mean Coordinate Overlap | Mean % Identity Diff | Mean Bit Score Ratio |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Significant Hits ($E \le 10^{-5}$)** ($N=8$) | 8 / 8 | 8 | **100.00%** | **0.002%** | **1.0022** |
| **Noise / Short Hits ($E > 10^{-5}$)** ($N=26$) | 26 / 26 | 26 | 88.46% | 1.006% | 1.0000 |
| **All Combined Hits** ($N=34$) | 130 / 109 | 34 | 91.18% | 0.770% (max: 14.12%) | 1.0005 ($\pm$0.02) |

**Execution Wall Time**: blastcpp: 47.3 ms | NCBI blastn: 31.5 ms (0.67x speedup ratio).

> [!NOTE]
> The significant-hit evaluation set in this historical benchmark comprises **$N=8$** homologous regions planted in phage and bacterial genomes ($E \le 10^{-5}$). The extensive **2,400-query ground-truth benchmark** reported in [`REPORT_SENSITIVITY.md`](REPORT_SENSITIVITY.md) serves as the primary statistical evidence for alignment sensitivity and coordinate accuracy across varying lengths and divergence levels.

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
| `planted_q01_85pct_minus` | Plus | 16718..16733 | 16718..16733 | 100.0% | 93.75% | 93.75% | 25.6 | 25.6 | 1.00e+00 | 5.40e-01 |
| `planted_q02_98pct_minus` | Minus | 9581..8782 | 9581..8782 | 100.0% | 97.88% | 97.88% | 1364.0 | 1364.6 | 0.00e+00 | 0.00e+00 |
| `planted_q02_98pct_minus` | Plus | 13341..13352 | 13341..13352 | 100.0% | 100.00% | 100.00% | 22.9 | 22.9 | 4.80e+00 | 4.70e+00 |
| `planted_q03_98pct_minus` | Minus | 43267..43250 | 43267..43250 | 100.0% | 88.89% | 88.89% | 24.7 | 24.7 | 4.10e-01 | 4.01e-01 |
| `planted_q03_98pct_minus` | Plus | 17171..17183 | 24895..24912 | 0.0% | 100.00% | 88.89% | 24.7 | 24.7 | 4.10e-01 | 4.01e-01 |
| `planted_q04_90pct_minus` | Minus | 44279..44136 | 44279..44136 | 100.0% | 89.80% | 89.80% | 196.0 | 197.0 | 6.29e-53 | 3.30e-53 |
| `planted_q04_90pct_minus` | Plus | 47137..47147 | 47137..47147 | 100.0% | 100.00% | 100.00% | 21.1 | 21.1 | 2.90e+00 | 2.80e+00 |
| `planted_q05_95pct_minus` | Minus | 36210..36196 | 36210..36196 | 100.0% | 93.33% | 93.33% | 23.8 | 23.8 | 1.40e+00 | 7.43e-01 |
| `planted_q05_95pct_minus` | Plus | 12886..12902 | 12886..12902 | 100.0% | 89.47% | 89.47% | 23.8 | 23.8 | 1.40e+00 | 7.43e-01 |
| `planted_q06_98pct_plus` | Plus | 17225..17239 | 17225..17239 | 100.0% | 93.33% | 93.33% | 23.8 | 23.8 | 4.70e+00 | 2.50e+00 |
| `planted_q07_80pct_plus` | Minus | 23555..23538 | 23555..23538 | 100.0% | 94.44% | 94.44% | 29.2 | 29.2 | 1.10e-01 | 5.95e-02 |
| `planted_q08_85pct_minus` | Minus | 44307..44160 | 44307..44160 | 100.0% | 85.14% | 85.14% | 165.0 | 165.4 | 1.07e-43 | 1.04e-43 |
| `planted_q08_85pct_minus` | Plus | 17972..17988 | 27385..27409 | 0.0% | 94.12% | 80.00% | 23.8 | 23.8 | 8.20e-01 | 4.30e-01 |
| `planted_q09_95pct_plus` | Plus | 23414..23424 | 23414..23424 | 100.0% | 100.00% | 100.00% | 21.1 | 21.1 | 2.80e+00 | 2.80e+00 |
| `planted_q10_95pct_plus` | Minus | 46922..46906 | 46922..46906 | 100.0% | 88.23% | 88.24% | 22.9 | 22.9 | 2.30e+00 | 2.30e+00 |
| `planted_q10_95pct_plus` | Plus | 5427..5826 | 5427..5826 | 100.0% | 94.75% | 94.75% | 621.0 | 621.6 | 1.35e-180 | 1.34e-180 |
| `planted_q11_98pct_plus` | Minus | 36591..36577 | 36591..36577 | 100.0% | 93.33% | 93.33% | 23.8 | 23.8 | 4.80e+00 | 2.60e+00 |
| `planted_q11_98pct_plus` | Plus | 32207..32219 | 32207..32219 | 100.0% | 100.00% | 100.00% | 24.7 | 24.7 | 1.40e+00 | 1.40e+00 |
| `planted_q12_98pct_plus` | Minus | 3302..3289 | 43306..43292 | 0.0% | 92.86% | 93.75% | 22.0 | 22.0 | 4.90e+00 | 2.60e+00 |
| `planted_q12_98pct_plus` | Plus | 26913..26924 | 26913..26924 | 100.0% | 100.00% | 100.00% | 22.9 | 22.9 | 1.40e+00 | 1.40e+00 |
| `planted_q13_98pct_plus` | Minus | 13440..13430 | 13440..13430 | 100.0% | 100.00% | 100.00% | 21.1 | 21.1 | 2.80e+00 | 2.80e+00 |
| `planted_q14_95pct_plus` | Minus | 17458..17446 | 17458..17446 | 100.0% | 100.00% | 100.00% | 24.7 | 24.7 | 6.60e-01 | 6.58e-01 |
| `planted_q14_95pct_plus` | Plus | 32251..32650 | 32251..32650 | 100.0% | 94.51% | 94.51% | 619.0 | 619.8 | 4.73e-180 | 4.70e-180 |
| `planted_q15_90pct_plus` | Minus | 14722..14699 | 14722..14699 | 100.0% | 82.14% | 82.14% | 23.8 | 23.8 | 1.40e+00 | 7.30e-01 |
| `planted_q15_90pct_plus` | Plus | 12092..12340 | 12092..12340 | 100.0% | 89.56% | 89.56% | 329.0 | 329.5 | 7.12e-93 | 7.04e-93 |
| `planted_q16_85pct_plus` | Minus | 27649..27638 | 27649..27638 | 100.0% | 100.00% | 100.00% | 22.9 | 22.9 | 2.30e+00 | 2.30e+00 |
| `planted_q16_85pct_plus` | Plus | 43535..43547 | 43535..43547 | 100.0% | 100.00% | 100.00% | 24.7 | 24.7 | 6.70e-01 | 6.65e-01 |
| `planted_q17_85pct_plus` | Plus | 28881..29030 | 28881..29030 | 100.0% | 83.77% | 83.77% | 160.0 | 160.9 | 4.63e-42 | 2.43e-42 |
| `planted_q18_100pct_plus` | Plus | 18876..18890 | 18876..18890 | 100.0% | 93.33% | 93.33% | 23.8 | 23.8 | 2.30e+00 | 1.20e+00 |
| `planted_q19_98pct_minus` | Minus | 40085..39686 | 40085..39686 | 100.0% | 97.52% | 97.52% | 681.0 | 681.2 | 0.00e+00 | 1.66e-198 |
| `planted_q19_98pct_minus` | Plus | 3186..3202 | 3186..3202 | 100.0% | 88.23% | 88.24% | 22.9 | 22.9 | 2.30e+00 | 2.30e+00 |
| `planted_q20_100pct_plus` | Minus | 14001..13990 | 14001..13990 | 100.0% | 100.00% | 100.00% | 22.9 | 22.9 | 2.30e+00 | 2.30e+00 |
| `planted_q20_100pct_plus` | Plus | 27504..27516 | 27504..27516 | 100.0% | 100.00% | 100.00% | 24.7 | 24.7 | 6.70e-01 | 6.61e-01 |

---

## 4. Analysis of Previously Truncated Cases (Part 12a Task 1 Verification)

Prior to the iterative window extension implemented in Part 12a Task 1, long alignments were bounded by fixed flanking margins (100 bp), causing artificial termination at window edges on large homologous regions:
1. **`planted_q02_98pct_minus`** (800 bp planted region):
   - **Before Fix**: blastcpp truncated to `9354..8782` (bit score 955 bits, missing 227 bp).
   - **After Fix**: Recovered full span `9581..8782` (bit score 1364.6 bits vs BLAST+ 1364.0 bits). Overlap: **100.0%**, coordinate error: **0 bp**.
2. **`planted_q10_95pct_plus`** (400 bp planted region):
   - **1-Based Coordinates**: `5427..5826` (inclusive span $= 5826 - 5427 + 1 = \mathbf{400}$ bases). Both BLAST+ and blastcpp start at 5427 and end at 5826. First 60 aligned columns are identical:
     ```
     Query  1     ACACAAATGTTGGATAGTGTTGCCTGCCCTTCAATCCAT-CATGACATAGTGAAGCGTAG  59
                  |||||||||||||||||||||||||| |||||||||||| | |||||||||||||| |||
     Sbjct  5427  ACACAAATGTTGGATAGTGTTGCCTGTCCTTCAATCCATCCCTGACATAGTGAAGCCTAG  5486
     ```
   - Bit score: 621.6 bits (blastcpp) vs 621.0 bits (BLAST+). Coordinate error vs BLAST+: **0 bp**; coordinate error vs truth (`5427..5826`): **0 bp**.
3. **`planted_q15_90pct_plus`** (250 bp planted region, truth start 12091..12340):
   - **1-Based Coordinates**: Both BLAST+ and blastcpp report `12092..12340` (inclusive span $= 12340 - 12092 + 1 = \mathbf{249}$ bases).
   - First aligned block:
     ```
     Query  2      CATGCCTTAAGAATAGTCCGCTGGTTGGTCCCTTCCTATTAGACTGCCTGGGGGACGAGC  61
                   || |||||||||| |||| |||||||||| ||||||||||||| |||||||||| |||||
     Sbjct  12092  CAGGCCTTAAGAAAAGTCGGCTGGTTGGTTCCTTCCTATTAGATTGCCTGGGGGTCGAGC  12151
     ```
   - In both engines, local alignment trims Query base 1 as an unaligned leading mismatch. Consequently, coordinate error vs BLAST+ is **0 bp**, while coordinate error vs truth start (12091) is **1 bp** due to terminal local alignment trimming.

---

## 5. Discussion of Architectural Differences

1. **Seeding Strategy**: `blastcpp` implements clean-room CSR counting-sort direct addressing ($7 \le k \le 13$) with configurable single-hit and two-hit ungapped extension rules (`HitRule::SingleHit` and `HitRule::TwoHit`). All validation benchmarks reported in this document were executed under the engine's default single-hit strategy (`hit_rule = HitRule::SingleHit`, $k=11$), whereas NCBI BLAST+ supports multi-volume memory-mapped indices, two-hit heuristic window scanning, and discontiguous seed templates (`megablast` / `dc-megablast`).
2. **Coordinate Formatting**: `blastcpp` strictly matches BLAST `outfmt 6` coordinate conventions, correctly representing Minus-strand subject coordinates ($s_{\text{start}} > s_{\text{end}}$).
3. **Statistical Scoring**: Both engines compute bit scores and E-values using Karlin-Altschul parameters ($\lambda = 0.625, K = 0.41$). Effective search spaces agree within 0.5%–2.8% on standard queries.
4. **Memory Model**: `blastcpp` loads database sequences into contiguous in-memory byte vectors with zero per-hit dynamic allocations during seeding.

---

## 6. See Also
- [`REPORT_SENSITIVITY.md`](REPORT_SENSITIVITY.md) – Ground-truth sensitivity benchmark across 2,400 planted queries (primary statistical evidence).
- [`REPORT_CALIBRATION.md`](REPORT_CALIBRATION.md) – Karlin-Altschul E-value calibration and empirical false-positive validation.
- [`REPORT_BACKENDS.md`](REPORT_BACKENDS.md) – Multi-backend architecture and runtime comparison.
