# Curated Benchmark Queries for Part 11c

This directory contains 3 curated nucleotide queries of length 500 bp used for the benchmark and comparison across all three backends (`local_engine`, `blastplus`, and `ncbi_remote`).

## Query Overview

| Query File | Description | Length | Source Accession | Identity to Wild-Type |
| :--- | :--- | :--- | :--- | :--- |
| `query1_lambda_500bp.fasta` | Enterobacteria phage lambda genomic fragment | 500 bp | `NC_001416.1` (1..500) | 100.0% |
| `query2_ecoli_500bp.fasta` | Escherichia coli K-12 MG1655 genomic fragment | 500 bp | `NC_000913.3` (1..500) | 100.0% |
| `query3_lambda_mut90_500bp.fasta` | Phage lambda variant with ~10% substitutions | 500 bp | Derived from `NC_001416.1` | 90.0% (450/500 identical) |

## Deterministic Generation Details for Query 3

- **Base Sequence**: `query1_lambda_500bp.fasta` (500 bp)
- **Random Number Generator Seed**: `42` (`python random.Random(42)`)
- **Number of Mutated Sites**: 50 (exactly 10.0% divergence, 90.0% pairwise identity)
- **Mutation Type**: Single nucleotide transition/transversion substitutions (no indels, preserving 500 bp length).
- **Mutated Sites (1-indexed)**:
  - Position 4: A -> G
  - Position 13: A -> T
  - Position 14: A -> G
  - Position 16: G -> A
  - Position 17: A -> T
  - Position 45: A -> G
  - Position 48: C -> T
  - Position 50: C -> A
  - Position 53: C -> G
  - Position 58: G -> A
  - Position 72: T -> G
  - Position 80: A -> G
  - Position 82: C -> T
  - Position 102: G -> T
  - Position 111: T -> C
  - Position 112: C -> T
  - Position 113: G -> A
  - Position 115: T -> G
  - Position 120: A -> C
  - Position 126: C -> A
  - Position 141: C -> T
  - Position 143: C -> A
  - Position 173: C -> G
  - Position 175: T -> A
  - Position 184: A -> C
  - Position 195: C -> A
  - Position 215: T -> C
  - Position 217: G -> C
  - Position 230: T -> C
  - Position 259: C -> T
  - Position 280: G -> C
  - Position 288: A -> C
  - Position 302: G -> C
  - Position 303: T -> C
  - Position 309: T -> A
  - Position 328: T -> G
  - Position 333: T -> C
  - Position 347: T -> G
  - Position 358: C -> T
  - Position 360: C -> T
  - Position 367: C -> A
  - Position 378: C -> T
  - Position 380: T -> G
  - Position 389: T -> A
  - Position 391: T -> G
  - Position 413: G -> T
  - Position 415: A -> C
  - Position 446: G -> A
  - Position 457: T -> C
  - Position 491: A -> G
