# blastcpp - Development and Design Notes

## Overview
`blastcpp` is an educational, clean-room implementation of a BLAST-like local nucleotide search algorithm (blastn-style) written in modern C++20 for an undergraduate graduation project. The goal is to demonstrate the algorithmic principles of seed-and-extend sequence alignment (indexing, word matching, two-hit ungapped extension, banded gapped extension with affine gaps, and Karlin-Altschul statistical significance) without depending on or wrapping NCBI BLAST+.

## Algorithm choices
- **Language & Standard**: Modern C++20 (`std::span`, `std::string_view`, concepts, RAII, zero-overhead abstractions, no raw owning pointers).
- **Sequence Representation**: 
  - Nucleotide sequences are stored in memory as contiguous byte vectors (`std::vector<uint8_t>`) using 1 byte per base.
  - Encoding schema: `A=0`, `C=1`, `G=2`, `T/U=3`, wildcard/ambiguous/gap = `N=4`.
  - Non-ACGT characters are mapped to `N` (code 4) which is excluded from seed generation to prevent spurious false-positive matches.
- **Coordinates & Strands**: 
  - 0-based half-open intervals `[start, end)` representing positions on the plus strand.
  - Coordinates for minus-strand hits are reported in standard half-open plus-strand coordinates with strand indicator.
- **Alignment Pipeline Stages**:
  1. *Database Indexing*: K-mer lookup table (hash / direct-address table for word size $k$).
  2. *Seed Finding*: Exact word matches of length $k$ between query and subject.
  3. *Ungapped Extension*: Bidirectional extension from seed with score accumulation and X-dropoff threshold.
  4. *Gapped Extension*: Dynamic programming with banded Smith-Waterman / Needleman-Wunsch with affine gap penalties.
  5. *Statistics*: Karlin-Altschul parameters ($\lambda, K, H$) to calculate bit scores and E-values.
  6. *Output*: Formatted pairwise alignments and tabular reports.

## Parameters & sources
- Standard blastn parameters (NCBI BLAST+ reference defaults):
  - Word size $k = 11$ (default for blastn).
  - Match reward: $+1$ (or $+2$).
  - Mismatch penalty: $-2$ (or $-3$).
  - Gap existence cost (open): $-5$.
  - Gap extension cost (extend): $-2$.
  - Ungapped X-dropoff parameter: $X_u = 20$.
  - Gapped X-dropoff parameter: $X_g = 30$.
  - Karlin-Altschul constants for $+1/-2$:
    - $\lambda \approx 1.374$ // TODO(verify): Confirm Karlin-Altschul $\lambda$ and $K$ against NCBI BLAST+ default matrices for nucleotide searches
    - $K \approx 0.711$
    - $H \approx 1.307$

## Differences from real BLAST
- In-memory database index rather than pre-formatted binary blastdb volumes (`.nin`, `.nhr`, `.nsq`).
- Focus on clean, readable modern C++ architecture over complex platform-specific assembly/SIMD optimizations.
- Simple, predictable memory footprint suitable for academic exploration and benchmarking.
- Web UI and direct API integration planned for graduation demo.

## Benchmarks
*(Will be populated in subsequent milestones as algorithmic phases and datasets are added)*
- Target datasets:
  - Synthetic test genomes / plasmids (small validation sets).
  - E. coli K-12 complete genome comparison against NCBI BLAST+.
- Metrics: Execution time, peak memory usage, sensitivity, specificity, and alignment score concordance with NCBI BLAST+.

## Known limitations
- Part 0: Project skeleton and core interface definitions only.
- Multi-threading / parallel search to be introduced in later optimization phases.
- Two-bit packed database storage is not currently implemented (1 byte per base used for clarity and simplicity).

---

### Milestone Log: Part 0 (Project Layout & Build System)
- Initialized project directory layout, CMake build system (targets: `blastcpp_core`, `blastcpp`, `blastcpp_tests`).
- Integrated Catch2 v3 via CMake `FetchContent`.
- Configured compiler warnings (`-Wall -Wextra -Wpedantic -Werror` / `/W4 /WX`).
- Defined core data models (`types.hpp`) and nucleotide encoding system (`encoding.hpp`, `encoding.cpp`).
- Added unit tests for encoding and initial types, passing with Catch2.
- Provided automated CI test runner script `scripts/check.sh`.
