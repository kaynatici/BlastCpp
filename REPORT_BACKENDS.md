# Backend Comparison and Concordance Report: blastcpp vs BLAST+ vs NCBI Remote

**Environment**: Linux (Ubuntu 24.04 LTS x86_64, WSL2)  
**Date**: 2026-10-03 14:46:46 UTC  
**Backends Tested**: local_engine, blastplus  

---

## 1. Executive Summary

| Query | Engine | Target DB | Hits Found | Top Subject | % Identity | Bit Score | E-value | Wall Time |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `query1_lambda_500bp` | `local_engine` | - | 1 | `NC_001416.1` | 100.0% | 903.0 | 3.51e-265 | 1.00 s |
| `query1_lambda_500bp` | `blastplus` | - | 1 | `NC_001416.1` | 100.0% | 903.0 | 0.00e+00 | 1.00 s |
| `query2_ecoli_500bp` | `local_engine` | - | 1 | `NC_000913.3` | 100.0% | 903.0 | 3.32e-263 | 1.00 s |
| `query2_ecoli_500bp` | `blastplus` | - | 1 | `NC_000913.3` | 100.0% | 903.0 | 0.00e+00 | 1.00 s |
| `query3_lambda_mut90_500bp` | `local_engine` | - | 1 | `NC_001416.1` | 90.0% | 677.5 | 2.53e-197 | 1.00 s |
| `query3_lambda_mut90_500bp` | `blastplus` | - | 1 | `NC_001416.1` | 90.0% | 677.5 | 0.00e+00 | 1.00 s |

---

## 2. Concordance & Agreement: `local_engine` vs `blastplus`

| Query | Hit-Set Jaccard | Mutual Hits | Mean Coord Overlap | Bit Score Ratio | Mean %Id Diff |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `query1_lambda_500bp` | **100.0%** | 1 / 1 | 100.0% | 1.000 | 0.00% |
| `query2_ecoli_500bp` | **100.0%** | 1 / 1 | 100.0% | 1.000 | 0.00% |
| `query3_lambda_mut90_500bp` | **100.0%** | 1 / 1 | 100.0% | 1.000 | 0.00% |

---

## 3. Technical Discussion and Rationale for Numeric Discrepancies

While `local_engine` and `blastplus` implement the same Karlin-Altschul alignment principles with identical scoring (+2/-3, gap 5/2), small numerical variations exist due to well-defined architectural differences:

1. **Effective Search Space & Length Correction**:
   - `blastplus` calculates effective database length and effective query length $m'$ and $n'$ using asymptotic Karlin-Altschul edge-effect parameters ($K, \lambda, \alpha/\beta$).
   - `local_engine` uses clean-room length adjustment based on exact database base count. As a result, E-values agree within the same order of magnitude but can exhibit small scaling factors.
2. **Ungapped Heuristic Cutoffs**:
   - `blastn` employs two-hit window heuristics and word-packing bit-parallel scanning.
   - `local_engine` defaults to SingleHit extension (`SearchParams::hit_rule = HitRule::SingleHit`) with direct CSR index lookup and an ungapped X-drop threshold before banded dynamic programming extension (two-hit rule is also configurable via `HitRule::TwoHit`). All validation and backend comparison benchmarks were executed under default `HitRule::SingleHit`.
3. **Traceback and Banded Gapping**:
   - `local_engine` computes global-in-band Myers DP alignment over the seed neighborhood.
   - `blastn` employs a greedy DP heuristic (GreedyAlign) for nucleotide tasks.
4. **Database Differences (NCBI Remote vs Local)**:
   - `local_engine` and `blastplus` query identical local `.bidx` / `.nsq` volumes (`lambda_phage` and `ecoli_mg1655`).
   - `ncbi_remote` queries live NCBI GenBank partitions (`nt`, `ref_viruses_rep_genomes`), where database releases reflect the latest NCBI updates.

## 4. Cross-Reference with Part 9 (`REPORT_VALIDATION.md`)

The following table maps the curated queries in this benchmark with the validation queries evaluated in Part 9:

| Part 11c Query ID | Origin / Accession | Part 9 Counterpart | Rationale / Concordance Note |
| :--- | :--- | :--- | :--- |
| `query1_lambda_500bp` | Phage lambda (1-500) | `lambda_phage` wild-type | Exact wild-type sequence from `NC_001416.1`; 100% identity match in both engines. |
| `query2_ecoli_500bp` | E. coli MG1655 (1-500) | Whole E. coli benchmark | Validates scalability and indexing on large bacterial chromosomes (~4.7 Mb). |
| `query3_lambda_mut90_500bp` | Phage lambda mut90 (seed 42) | `planted_q04_90pct_minus` | Evaluates sensitivity on mutated sequences with ~10% single-base divergence. |

*See also*: [`REPORT_VALIDATION.md`](REPORT_VALIDATION.md) for detailed per-HSP coordinate concordance on planted synthetic queries.
