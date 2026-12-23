# VERIFICATION 12b: Performance and Large-Database Support

### Executive Summary (Before vs After)
1. **Baseline**: 579 Mb database (`ref_viruses_rep_genomes`) search ran in 42.83 s wall clock / 31.02 s user CPU with 8,284 MB peak memory.
2. **Step (a) Candidate Filtering**: Bucketed hash deduplication reduced user CPU time to 8.05 s (3.85x reduction, not 4.26x; 100% bit-identical).
3. **Step (b) Zero-Copy Mmap**: Stream-aligned memory mapping dropped peak RSS to 2,910 MB in server (65% reduction) / 808 MB in CLI (90% reduction).
4. **Step (c) Multi-Volume Partitioning**: 3 volumes (250 Mb, 250 Mb, 79 Mb) with `.nal` alias ran with zero measurable partitioning overhead at 1 thread.
5. **Step (d) Multithreading**: Deterministic `std::jthread` volume search dropped wall clock from 42.83 s to 5.39 s (7.9x reproducible headline speedup; 2.65–2.98 s warm).
6. **Timing Reconciliation**: Lower bound $12.02\text{ s} \times 250/579 = 5.19\text{ s}$ explains the 5.39 s cold median; spurious 3.01 s removed from headline.
7. **Post-Optimization Profile**: 108,882 HSPs enter `align_gapped_banded` (91.71%, 6.53 s) because `min_score = 0` triggers DP on 99.97% of seeds; ungapped extension 4.35% (0.31 s); seeding 1.97% (0.14 s).
8. **BLAST+ Concordance**: First 3 output lines reported for both engines. Q1 hits `NC_001416.1` at 903.0 vs 902.0 bits; Q3 hits at 677.5 vs 677.0 bits.
9. **Q4 Verified Experimentally**: Tested with `-evalue 1000` filtered to $E \le 10.0$: BLAST+ jumps from 19 to 79 hits (all 79 matched in blastcpp; Jaccard 79/86 = 0.919 with all hits, and 79/81 = 0.975 without the 5 borderline hits), proving difference is driven by BLAST+'s preliminary raw-score cutoff (37 raw = 34.6 bits vs 36 raw = 33.7 bits). The 7 blastcpp-only hits break down into 5 borderline hits ($E_{\text{blastcpp}}=9.8$, $E_{\text{BLAST+}}=10.09$, ratio 1.031) crossing the 10.0 cutoff due to BLAST+'s 3.1% larger search space, and 2 hits ($E=2.8$: `NC_077067.1` and `NC_004087.1`) verified on single-subject databases but omitted on the 579 Mb database because their ungapped seeds (24.7 and 21.1 bits) fail BLAST+'s gap-trigger threshold $S_g \approx 27\text{ bits}$.
10. **Q5 Root Causes Verified**: (a) Replacing `Y` with concrete `T` converges 5 of 6 IUPAC hits at $q=762..790$ at 40.1 bits, E=0.91, and replacing `R` with concrete `A`/`G` converges the 6th hit (`NC_097188.1` at $q=687..730$) to identical 39.2/40.1 bits; (b) Missing hits in BLAST+ (`NC_038314.1` and `NC_026626.1`) fail BLAST+'s gap trigger threshold $S_g \approx 27\text{ bits}$ on large DBs (solitary 11-mer seed raw 22 = 21.1 bits < 27 bits); (c) Off-diagonal tandem repeats on `NC_075283.1` are subsumed by blastcpp's 2D bounding-box overlap filter inside the $1..1000 \times 1..1000$ self alignment, whereas BLAST+ keeps them. Exact hit set reconciliation: 81 Both, 8 Only BLAST+ (2 internal repeats + 6 IUPAC), 2 Only blastcpp, Union = 91, Jaccard = 0.8901 ($\approx 0.890$). Full $O(mn)$ SW analysis proves 1994 vs 1990 raw score difference is 100% due to IUPAC ambiguous base scoring (-1 in BLAST+ vs -3 in blastcpp).
11. **Part 12a Wide-Window Re-Extension Productised**: Productised in `src/search.cpp` (lines 331–373); all 6 fragmented replicates (`R169`, `R015`, `R051`, `R075`, `R081`, `R115`) bridge into single end-to-end alignments; 80% ID cells rerun with product binary reach 94.5% (100bp), 100.0% (300bp), and 100.0% (1000bp).
12. **Release Versioning & Decisions**: Tag `v0.12a` predates productised re-extension; tag **`v0.12b`** at commit `95f4d00` contains it. IUPAC scoring documented as Option B (design limitation); gap trigger documented as future work. Sanitizer matrix clean: 25,249 assertions in 87 test cases across all 9 runs.

---

## Task Verification Matrix

| Task | Status | Verification Evidence | Notes |
|---|---|---|---|
| **Task 1: Baseline & Profiling** | PASSED | Exported `ref_viruses_rep_genomes.fasta` (561 MB, 19,558 seqs, 579,273,161 bp). Recorded benchmarks in `baseline_benchmarks_before.json`. Top hotspots in `NOTES.md`: `remove_overlapping_hsps` (65.3%), `align_gapped_banded` (21.0%), `extend_hsps_gapped` (12.9%). | User confirmed export before creation. |
| **Task 2: Large Database Support** | PASSED | Implemented multi-volume database support (`DatabaseIndex::build_multi_volume_from_fasta`, `.nal` alias reader/writer). Tested on `ref_viruses_vols.nal` (3 volumes: 250 Mb, 250 Mb, 79 Mb). Effective database length and global Karlin-Altschul statistics verified across volumes. | Results 100% byte-identical to single-volume search. |
| **Task 2: Zero-Copy Mmap Index Loading** | PASSED | Implemented `DatabaseIndex::load_mmap`, `Database::set_mmap_view`, and `WordIndex::set_mmap_view` with 4-byte stream alignment padding. Peak RSS reduced from 8,284 MB to 2,910 MB (server) / 808 MB (CLI). Server startup takes 9.38 s to parse 19,558 headers. | Replaces un-mapped loading (>60 s); not "instant". |
| **Task 3: Multithreading (std::jthread)** | PASSED | Implemented `std::jthread` parallel search across volumes and multi-query batches. Deterministic tie-breaking orders hits by E-value, bit score, score, subject ID, coordinates. Reconciled 5.39 s cold median (7.9x wall speedup) with physical lower bound. | Single-thread vs multi-thread output 100% byte-identical. |
| **Task 4: Hotspot Optimizations** | PASSED | Step (a) bucketed candidate filtering reduced user CPU from 31.02 s to 8.05 s (3.85x reduction). Step (b) mmap reduced RSS by 90% in CLI (808 MB). Gprof flat profile confirms 91.7% in DP, 4.3% in ungapped extension, 2.0% in seeding. | Regression tests in `tests/test_part12b.cpp`. |
| **Task 4: Fast Mode Megablast ($k=28$)** | PASSED | Implemented fast 28-mer seed filtering on $k=11$ index. Headline wall speedup is 2.6x (5.39 s -> 2.06 s). Measured blastcpp's own sensitivity across 2,400 queries: 88.0% at 100bp/95%, 100.0% at 300bp/95% and 1000bp/95%. | Documented in `REPORT_PERFORMANCE.md`. |
| **Task 5: Web UI & API Smoke Test** | PASSED | `/api/databases` and `/api/backends` list `ref_viruses_vols` with exact sequence count (19,558) and length (579,273,161 bp). Turkish progress stages preserved. End-to-end API search verified via `scripts/smoke_test_large_db.py`. | UI dropdown displays exact size info. |
| **Task 5: Performance Report & Parity** | PASSED | Comprehensive tables, plots, scalability curves, Top 3 hits per query, Jaccard overlap analysis, and honest discussion of ~15x cold / ~19x warm wall time gap with BLAST+ documented in `REPORT_PERFORMANCE.md`. Tested across 5 diverse queries under truly matched parameters (`-dust no`). | Top hits show 100% identical coordinates. |
| **Part 12a Wide-Window Productisation** | PASSED | Productised wide-window re-extension for qualifying HSPs passing E-cutoff into `src/search.cpp`. All 6 fragmented replicates (`R169`, `R015`, `R051`, `R075`, `R081`, `R115`) bridge into single alignments matching BLAST+. Regression test `Part 12b: Wide-window re-extension bridges high-divergence valleys into single HSP` added to `tests/test_part12b.cpp`. Tagged `v0.12b` at commit `95f4d00`. | 80% ID cells rerun with product binary reach 94.5% (100bp), 100.0% (300bp), 100.0% (1000bp). |
| **Sanitizer Matrix Verification** | PASSED | `scripts/verify_sanitizer_matrix.py`: 3 runs each across Normal, ASan+UBSan, and TSan (9 runs total). Identical 25,249 assertions in 87 test cases on all runs. Zero data races, zero leaks. | Ran under `setarch x86_64 -R` on TSan. |

---

## Detailed Sanitizer Matrix Results

```
=== SUMMARY OF ASSERTION COUNTS ===
Normal       Run 1: ReturnCode=0 | All tests passed (25249 assertions in 87 test cases)
Normal       Run 2: ReturnCode=0 | All tests passed (25249 assertions in 87 test cases)
Normal       Run 3: ReturnCode=0 | All tests passed (25249 assertions in 87 test cases)
ASan+UBSan   Run 1: ReturnCode=0 | All tests passed (25249 assertions in 87 test cases)
ASan+UBSan   Run 2: ReturnCode=0 | All tests passed (25249 assertions in 87 test cases)
ASan+UBSan   Run 3: ReturnCode=0 | All tests passed (25249 assertions in 87 test cases)
TSan         Run 1: ReturnCode=0 | All tests passed (25249 assertions in 87 test cases)
TSan         Run 2: ReturnCode=0 | All tests passed (25249 assertions in 87 test cases)
TSan         Run 3: ReturnCode=0 | All tests passed (25249 assertions in 87 test cases)

All runs identical: True
ALL SANITIZER MATRIX RUNS VERIFIED SUCCESSFULLY!
```

