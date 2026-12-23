# Curated Benchmark Queries for blastcpp

This directory contains curated nucleotide queries used for benchmarks and validation across all three backends (`local_engine`, `blastplus`, and `ncbi_remote`) and large database evaluation (`ref_viruses_rep_genomes`).

## Query Overview

| Query File | Description | Length | Source Accession | Identity to Wild-Type |
| :--- | :--- | :--- | :--- | :--- |
| `query1_lambda_500bp.fasta` | Enterobacteria phage lambda genomic fragment | 500 bp | `NC_001416.1` (1..500) | 100.0% |
| `query2_ecoli_500bp.fasta` | Escherichia coli K-12 MG1655 genomic fragment | 500 bp | `NC_000913.3` (1..500) | 100.0% |
| `query3_lambda_mut90_500bp.fasta` | Phage lambda variant with ~10% substitutions | 500 bp | Derived from `NC_001416.1` | 90.0% (450/500 identical) |
| `query4_valinor_100bp.fasta` | Valinorvirus arda clone CG170 fragment | 100 bp | `NC_075283.1` (1..100) | 100.0% |
| `query5_valinor_1000bp.fasta` | Valinorvirus arda clone CG170 fragment | 1000 bp | `NC_075283.1` (1..1000) | 100.0% |

## Deterministic Generation Details for Query 3

- **Base Sequence**: `query1_lambda_500bp.fasta` (500 bp)
- **Random Number Generator Seed**: `42` (`python random.Random(42)`)
- **Number of Mutated Sites**: 50 (exactly 10.0% divergence, 90.0% pairwise identity)
- **Mutation Type**: Single nucleotide transition/transversion substitutions (no indels, preserving 500 bp length).
