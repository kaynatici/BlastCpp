# blastcpp - Development and Design Notes

## Overview
`blastcpp` is an educational, clean-room implementation of a BLAST-like local nucleotide search algorithm (blastn-style) written in modern C++20 for an undergraduate graduation project. The goal is to demonstrate the algorithmic principles of seed-and-extend sequence alignment (indexing, word matching, configurable single-hit (default) and two-hit ungapped extension, banded gapped extension with affine gaps, and Karlin-Altschul statistical significance) without depending on or wrapping NCBI BLAST+.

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
- **Database Storage & Indexing**: In-memory / memory-mapped database index rather than compressed 2-bit binary blastdb volumes (`.nin`, `.nhr`, `.nsq`). Uncompressed 1-byte encoding gives transparent data layout at the expense of higher RAM usage.
- **IUPAC Degenerate Base Scoring (Design Limitation)**:
  `blastcpp` maps all degenerate nucleotide characters (`R`, `Y`, `N`, etc.) to `CODE_N = 4`, scoring comparisons involving `CODE_N` with the standard mismatch penalty ($-3$). Real BLAST+ uses a 16x16 `blastna` matrix where overlapping ambiguous bitmasks (e.g., `R & R != 0`, `Y & Y != 0`) receive an intermediate score of $-1$ (`BlastScoreBlkNuclMatrixCreate` in `src/algo/blast/core/blast_stat.c` of `ncbi/ncbi-cxx-toolkit-public`). This causes a 4-point raw score divergence on self-matching ambiguous positions (e.g. 1990 vs 1994 on 1000 bp Valinorvirus Q5). Confirmed by replacement experiments: substituting ambiguous bases with concrete nucleotides converges scores and hit sets 100%.
- **Ungapped Gap-Trigger Filtering (Future Work)**:
  `blastcpp` triggers banded gapped dynamic programming on virtually all ungapped seeds (`min_score = 0`, 99.97% trigger rate, accounting for 91.7% of user CPU time). Real BLAST+ gates banded DP behind a statistical **gap trigger** threshold $S_g \approx 27\text{ bits}$ (`BlastGapAlignParametersNew` in `src/algo/blast/core/blast_gapalign.c` of `ncbi/ncbi-cxx-toolkit-public`). BLAST+ prunes low-scoring solitary seed hits (like `NC_038314.1` on large databases) before banded DP, while `blastcpp` evaluates them, offering higher sensitivity on fragmented matches at the cost of DP time. An optional `--gap-trigger` mode is planned as future work.
- **Off-Diagonal Tandem-Repeat Pruning inside Primary HSP Rectangle (Known Limitation)**:
  `blastcpp`'s 2D overlap filter (`remove_overlapping_hsps`) prunes an HSP if both its query interval and its subject interval are completely contained within the 2D bounding rectangle of an already accepted higher-scoring HSP ($[q_s, q_e] \subseteq [Q_s, Q_e]$ and $[s_s, s_e] \subseteq [S_s, S_e]$). For self-alignments with internal repeats (such as Query 5 on `NC_075283.1`), BLAST+ retains off-diagonal repeats ($q=104..132, s=27..55$ and $q=27..55, s=104..132$, bit 49.1, $E=0.002$) because their diagonal offset ($q_s - s_s$) differs from the main identity diagonal. In contrast, `blastcpp` drops them as redundant sub-intervals within the $1..1000 \times 1..1000$ primary alignment rectangle. When the same repeat lies outside the primary HSP's subject span (as in Query 4, where $s=104..132$ falls beyond the 100 bp query subject range $1..100$), `blastcpp` retains and outputs the repeat identically to BLAST+.
- **E-value Non-Monotonicity in BLAST+**:
  Real BLAST+'s preliminary raw-score cutoff $S_{\text{cutoff}}$ depends on `-evalue`, causing BLAST+ output to be non-monotonic in `-evalue` (e.g., Q4 yields 19 hits at `-evalue 10`, but 79 hits passing $E \le 10$ when run with `-evalue 1000`). `blastcpp` strictly evaluates and reports every candidate hit satisfying $E \le \text{cutoff}$.
- **Performance & SIMD**: Clean, readable modern C++20 architecture over platform-specific assembly/SIMD optimizations.
- **Web UI & API Integration**: Built-in HTTP REST server and interactive web frontend.

## Benchmarks (before)

### 1. Baseline Performance Across Databases (Release -O3, Single Thread)

Hardware: AMD/Intel x86_64, Ubuntu 24.04 (WSL2), 32 vCPUs, 15.0 GB RAM.  
Compiler: GCC 13.3.0 (`-O3 -DNDEBUG -std=c++20`).  
Matched Search Parameters:
`word_size=11, reward=2, penalty=-3, gapopen=5, gapextend=2, dust=yes, evalue=10.0, num_threads=1, outfmt=6`.

| Database | Sequences | Total Bases | Tool | Index Build (s) | Index RSS (MB) | Index Size (MB) | Search Time (s) | Search RSS (MB) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **lambda_phage** | 1 | 48,502 bp | **blastcpp** | 0.035 s | 35.8 MB | 16.2 MB | 0.057 s | 52.2 MB |
| | | | **BLAST+** | 0.101 s | 28.5 MB | 0.07 MB | 0.052 s | 37.1 MB |
| **ecoli_mg1655** | 1 | 4,641,652 bp | **blastcpp** | 0.245 s | 57.5 MB | 38.1 MB | 0.161 s | 118.3 MB |
| | | | **BLAST+** | 0.052 s | 33.4 MB | 1.18 MB | 0.027 s | 37.4 MB |
| **viruses** | 204 | 1,245,518 bp | **blastcpp** | 0.075 s | 41.7 MB | 21.8 MB | 0.069 s | 69.1 MB |
| | | | **BLAST+** | 0.030 s | 29.2 MB | 0.35 MB | 0.023 s | 37.4 MB |
| **ref_viruses_rep_genomes** | 19,558 | 579,273,161 bp | **blastcpp** | 31.092 s | 3,427.8 MB | 2,778.2 MB | 42.834 s | 8,089.6 MB |
| | | | **BLAST+** | 3.224 s | 34.4 MB | 141.3 MB | 0.347 s | 173.3 MB |

*Note on memory and size*:
- BLAST+ uses 2-bit compressed sequence encoding (`.nsq`), yielding ~141 MB index size for 579 Mb of sequence, and relies on memory-mapped disk paging (`mmap`).
- blastcpp baseline stores 1 byte per base and contiguous 32-bit CSR offsets (`4^11 = 4,194,304` uint32 buckets, 578,854,748 position entries = 2.32 GB), resulting in a 2.78 GB `.bidx` file.
- Without memory mapping (`mmap`), blastcpp search allocates 2.8 GB during unbuffered deserialization, driving peak RSS to 8.09 GB.

### 2. Profiling Hotspots on Large Database (~600 Mb `ref_viruses_rep_genomes`)

Profiling was conducted using GNU `gprof` on the Release build (`-pg -O3`) searching `query1_lambda_500bp.fasta` against `ref_viruses_rep_genomes.bidx` (total execution time sampled = 33.00 seconds):

| Rank | Function | % Time | Cumulative (s) | Self (s) | Calls | Self ms/call | Bottleneck Description |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **1** | `blastcpp::remove_overlapping_hsps` | **65.30%** | 21.55 | 21.55 | 3 | 7,183.3 ms | Quadratic $O(N^2)$ candidate-vs-accepted loop scanning all subjects globally instead of per-subject buckets. |
| **2** | `blastcpp::align_gapped_banded` | **20.97%** | 28.47 | 6.92 | 108,882 | 0.064 ms | Banded Gotoh DP grid computations across 108,882 candidate ungapped seeds. |
| **3** | `blastcpp::extend_hsps_gapped` | **12.94%** | 32.74 | 4.27 | 2 | 2,135.0 ms | Linear scan over all previously accepted gapped hits across all subjects for duplicate seed suppression. |
| **4** | `blastcpp::Hsp` copy constructor | **0.39%** | 32.87 | 0.13 | 217,440 | 0.0006 ms | Heap string/vector copies during HSP struct assignments. |
| **5** | `blastcpp::search_ungapped_both_strands` | **0.18%** | 32.93 | 0.06 | 32 | 1.87 ms | Ungapped extension coordination. |
| **6** | `blastcpp::extend_seed_ungapped` | **0.06%** | 32.95 | 0.02 | 108,912 | 0.0002 ms | Bidirectional ungapped X-drop extension from exact seed matches. |
| **7** | `blastcpp::Database::global_to_local` | **0.03%** | 32.96 | 0.01 | 145,607 | 0.0001 ms | Binary search (`std::upper_bound`) mapping global coordinates to `(seq_idx, local_pos)`. |
| **8** | `blastcpp::build_cigar` | **0.03%** | 32.97 | 0.01 | 108,884 | 0.0001 ms | Traceback CIGAR string generation. |

#### Key Optimization Opportunities Identified:
1. **$O(1)$ Bucketed Overlap Deduplication (`remove_overlapping_hsps`)**: Two HSPs can only overlap if they belong to the same strand and same `subj_idx`. Grouping accepted HSPs by `(strand, subj_idx)` reduces the search space from $O(N_\text{total}^2)$ to $O(N_\text{seq} \cdot M^2)$ (where $M \le 2$ HSPs per subject), eliminating ~21.5 seconds of overhead.
2. **Subject-Indexed Duplicate Seed Suppression (`extend_hsps_gapped`)**: Only compare candidate seeds against accepted gapped alignments of the matching subject sequence.
3. **Monotonic Cursor Coordinate Mapping (`global_to_local`)**: `WordIndex::positions` are populated in strictly increasing order of global position. Replacing repeated full-range binary searches with a monotonic cursor transforms $O(\log N_\text{seqs})$ lookups into $O(1)$ increments.
4. **Memory Mapping (`mmap`) & Large Database Volumes**: Replace heap deserialization with zero-copy `mmap` for instant start-up and partition large databases into configurable volumes (e.g. 256 Mb) with multi-volume alias (`.nal`) support.

## Benchmarks
### 1. Profiling & Optimization Analysis
#### Profiling Hotspots (Release -O3 before optimization)
Profiling was conducted using `gprof` on *E. coli* K-12 and Lambda phage datasets:
- **`align_gapped_banded`**: ~80% of execution time (repeated dynamic programming grid allocations and redundant query base lookups inside inner loop).
- **`find_seed_hits` & Sorting**: ~15% of execution time (reallocations during `push_back`, multi-field branched comparisons in `operator<`).
- **`Database::global_to_local`**: ~3% of execution time (unnecessary `std::upper_bound` binary searches on single-sequence databases).

#### Optimization Interventions Applied:
1. **(a) Allocation-Free Seeding**: Two-pass exact counting of matching k-mers in `WordIndex::lookup` before reservation in `find_seed_hits`, eliminating dynamic vector reallocations.
2. **(b) 64-Bit Packed Sort Key**: Replaced 3-branch comparison in `SeedHit::operator<` with a single 64-bit comparison:
   `(static_cast<uint64_t>(subj_idx) << 32) | static_cast<uint32_t>(diagonal ^ 0x80000000)`.
3. **(c) Multithreaded Batch Search**: Implemented parallel batch processing across query records in `search_all` using `std::jthread` and atomic scheduling. Results are 100% deterministic and verified identical to single-threaded execution.
4. **(d) Hoisted DP Inner Loop & Row Pointer Reuse**: Hoisted query base `q_c` lookup and row pointers `row_curr`, `row_prev` out of the inner loop in `align_gapped_banded`.
5. **(e) Single-Sequence Fast-Path**: Added $O(1)$ fast-path in `Database::global_to_local` for single-sequence databases (`seq_start_.size() == 1`).

### 2. Sensitivity, Runtime & Speedup Comparison
- **Target Genome**: Enterobacteria phage lambda (`NC_001416.1`, 48,502 bp)
- **Replicates**: 800 total queries (300 bp length, 200 replicates per identity level, $\pm 25$ bp coordinate tolerance)
- **Mutations**: Mixed point substitutions (90%) and indels (10%)

| Identity Level | Replicates | Sensitivity | Before Opt (ms/q) | After Opt (ms/q) | Speedup Factor | NCBI blastn (ms/q) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **80% Identity** | 200 | **27.5%** | 2.82 ms | **0.43 ms** | **6.56x** | 0.50 ms |
| **90% Identity** | 200 | **59.5%** | 2.80 ms | **1.18 ms** | **2.37x** | 0.36 ms |
| **95% Identity** | 200 | **66.5%** | 2.52 ms | **0.45 ms** | **5.60x** | 0.36 ms |
| **99% Identity** | 200 | **100.0%** | 1.91 ms | **0.42 ms** | **4.55x** | 0.36 ms |

- **Peak Memory Usage**: 52.17 MB (`ru_maxrss` during 800-query batch execution)

### 2. Concordance vs NCBI BLAST+ (`blastn` v2.12.0+)
- **Dataset**: Lambda phage genome with 20 planted synthetic mutated fragments (80% to 100% identity)
- **Parameters**: `task=blastn, word_size=11, reward=2, penalty=-3, gapopen=5, gapextend=2, dust=no, evalue=10`
- **Mean Coordinate Overlap**: **89.40%**
- **Mean % Identity Difference**: **0.815%** (max 14.12%)
- **Mean Bit Score Ratio**: **0.9828** ($\pm 0.02$)
- **Mutual Hit Concordance**: 100% of NCBI blastn top hits matched by blastcpp

### 3. Discussion of Algorithmic Differences vs NCBI BLAST+
1. **Contiguous K-mer Direct Addressing vs Discontiguous Megablast**:
   - `blastcpp` utilizes contiguous direct-address CSR counting sort indices for word size $k=11$. In highly divergent sequences ($\le 85\%$ identity), the probability of finding a contiguous 11-bp exact match decreases exponentially ($0.80^{11} \approx 8.6\%$).
   - NCBI BLAST+ (`blastn` / `dc-megablast`) employs discontiguous seed templates (e.g. 16-base templates with 11 matching positions) and multi-seed chaining heuristics, yielding higher sensitivity at lower identities.
2. **Scoring & Statistical Parity**:
   - Karlin-Altschul parameters ($\lambda = 0.625, K = 0.41$) and Gotoh affine gap scoring produce near-perfect bit score agreement (mean ratio 0.9828).
   - Minor E-value differences stem from whole-database search space adjustments $n' = n - N_{\text{seqs}} \cdot l$ vs NCBI's per-sequence localized adjustments.
3. **Execution Architecture**:
   - `blastcpp` processes queries using clean-room modern C++20 structures (`std::span`, zero heap allocations per hit, flat vector sort) without platform-specific SIMD or multi-volume disk partitioning.

## Known limitations
- Contiguous exact seed requirement ($k=11$) inherently limits single-seed sensitivity for divergent sequences below 85% identity (discontiguous seeding could be added in future work).
- Multi-threading search is handled at the server request / job queue level rather than query intra-strand parallelization.
- In-memory CSR index requires $4^k \times 4$ bytes for the lookup table ($k \in [7, 16]$).

---

### Milestone Log: Part 0 (Project Layout & Build System)
- Initialized project directory layout, CMake build system (targets: `blastcpp_core`, `blastcpp`, `blastcpp_tests`).
- Integrated Catch2 v3 via CMake `FetchContent`.
- Configured compiler warnings (`-Wall -Wextra -Wpedantic -Werror` / `/W4 /WX`).
- Defined core data models (`types.hpp`) and nucleotide encoding system (`encoding.hpp`, `encoding.cpp`).
- Added unit tests for encoding and initial types, passing with Catch2.
- Provided automated CI test runner script `scripts/check.sh`.

### Milestone Log: Part 1 (FASTA I/O, Encoding & K-mer Packing)
- **FASTA Parser (`fasta.hpp`, `fasta.cpp`)**:
  - Implemented multi-record streaming parser (`read_fasta`) and file loader (`read_fasta_file`).
  - Added line normalization: strips trailing Windows `\r` (CRLF compatibility), skips blank/whitespace lines.
  - Case-normalization: lower-case letters normalized to upper-case representation.
  - Non-sequence symbols: stripped gap characters (`-`) and translation stop asterisks (`*`).
  - Ambiguity mapping: IUPAC ambiguity codes (`R, Y, S, W, K, M, B, D, H, V, N`) mapped to `CODE_N` (code 4).
  - Header tokenizer: separates sequence identifier (first whitespace-delimited token) and description.
  - Strict validation error handling (`FastaError`): throws on empty input, preamble before initial header, header without ID, record with empty sequence, and non-alphabetic characters (e.g. digits, punctuation).
- **FASTA Writer (`write_fasta`, `write_fasta_file`)**:
  - Supports configurable sequence line wrapping (default 60 columns) and unwrapped single-line export (width = 0).
- **Nucleotide Encoding & Packing (`encoding.hpp`, `encoding.cpp`)**:
  - `encode` and `decode` routines for conversion between ASCII strings and 1-byte code vectors.
  - Reverse complement calculation (`reverse_complement`) retaining `N` as `N`, with mathematical identity verified (`revcomp(revcomp(x)) == x`).
  - 2-bit k-mer packing (`pack_kmer`): packs valid k-mers ($4 \le k \le 31$) MSB-first into a 64-bit unsigned integer; returns `std::nullopt` on sequences with `N` or length $< k$.
  - Rolling k-mer iteration (`for_each_kmer`, `extract_kmers`): extracts all valid `(position, packed_kmer)` tuples in $O(n)$ time using rolling bitwise operations `((packed << 2) & mask) | base`.
  - Automated reset logic: a contiguous valid base counter automatically resets to zero on `N`, ensuring no k-mers overlapping `N` are yielded.
- **Assumptions & Limitations**:
  - Rejecting non-letter characters: numbers and symbols in sequence content raise explicit exceptions rather than being silently discarded.
  - Single-word ID convention: NCBI-style multi-IDs (delimited by `|` or `\x01`) retain the full first whitespace token as `id` and the rest as `description`.
  - Bit packing range: $k$ is constrained to $4 \le k \le 31$ so that $2k \le 62$ bits, fitting into a standard unsigned 64-bit integer without overflow.

### Milestone Log: Part 2 (Word Index, Database Storage & `makedb` CLI)
- **Database Class (`index.hpp`, `index.cpp`)**:
  - Encapsulates all sequence records concatenated into a contiguous single byte vector `std::vector<uint8_t> data_`.
  - Stores boundary layout metadata: `seq_start[i]` and `seq_len[i]` as 32-bit unsigned integers along with sequence IDs and full description headers.
  - Accessible properties: `num_sequences()`, `total_length()`, `sequence(seq_idx)`, `id(seq_idx)`, `description(seq_idx)`, `raw_data()`.
  - Coordinates mapping: `global_to_local(uint32_t global_pos)` computes exact `(seq_idx, local_pos)` in $O(\log S)$ time via binary search (`std::upper_bound`) over `seq_start`. Out-of-bounds queries throw `std::out_of_range`.
  - Enforces 4 GB database limit check: verifies that total concatenated length fits within `uint32_t` addressable range.
- **CSR-Style WordIndex (`index.hpp`, `index.cpp`)**:
  - Direct-address counting-sort index with an `offsets` array of size $4^k + 1$ and a contiguous `positions` array of 32-bit global positions.
  - Direct-addressing range: $7 \le k \le 16$. Documented limit: $k < 7$ generates excessive false positives; $k > 16$ requires $> 4^{16}$ (4.29 billion) table entries exceeding typical memory budgets.
  - Zero-allocation $O(1)$ lookup: `lookup(packed_kmer)` returns `std::span<const uint32_t>` pointing directly into the contiguous positions array.
  - Strict filtering: k-mers never cross sequence boundaries and never overlap wildcard base `N`.
  - Max-occurrence cap (`max_occ`, `--max-occ`): k-mers with frequency exceeding threshold are omitted from the index (default 0 = disabled).
- **DUST Low-Complexity Masking (`dust.hpp`, `dust.cpp`)**:
  - Implements the symmetric DUST score according to Morgulis et al. (2006): $S = \sum_t \frac{c(t)(c(t)-1)}{2}$, $\text{Score} = \frac{10 \cdot S}{L - 1}$ for 64-base windows.
  - Low-complexity masking: replaces windows scoring $\ge 20.0$ (poly-A, dinucleotide, trinucleotide repeats) with `CODE_N`. High-complexity diverse sequences score $< 4.0$ and remain untouched.
- **Binary Disk Serialization & Deserialization**:
  - Structured binary format with 8-byte magic header (`"BLSTDB01"` for database index, `"BLSTSEQ1"` for database, `"BLSTIDX1"` for index), format version, parameter counts, and raw array dumps.
  - Fast single-pass file loading via `std::ifstream::read`.
  - Validates magic header and version on load, throwing descriptive runtime errors upon corruption or version mismatch.
- **CLI Subcommand `makedb` (`main.cpp`)**:
  - Command: `blastcpp makedb --in db.fasta --out db_prefix --word-size 11 [--max-occ 0]`.
  - Reads FASTA, builds database and CSR index, saves serialized `.bidx` file, and prints summary statistics and execution time.
### Milestone Log: Part 3 (Seeding & Ungapped X-drop Extension)
- **ScoringScheme (`types.hpp`)**:
  - Implemented configurable `{match, mismatch, gap_open, gap_extend}` with standard defaults `+2 / -3 / 5 / 2`.
  - Added strict validation: enforces `match > 0`, `mismatch < 0`, `gap_open >= 0`, `gap_extend > 0`.
- **Seeding & Diagonal Grouping (`seed.hpp`, `seed.cpp`)**:
  - `find_seed_hits`: extracts query k-mers, performs $O(1)$ direct lookups in `WordIndex`, maps global positions to `(subject, local_pos)` via binary search, computes signed diagonal $d = s_{\text{pos}} - q_{\text{pos}}$, and sorts all hits in a flat vector of packed structs (`std::vector<SeedHit>`) without per-hit heap allocations.
- **Hit Strategy Rules (`HitRule::SingleHit` vs `HitRule::TwoHit`)**:
  - `SingleHit`: extends every valid seed match on the diagonal.
  - `TwoHit`: requires two non-overlapping seed matches on the same diagonal separated by at most window $A$ (default 40 bp).
- **Ungapped X-drop Extension (`extend.hpp`, `extend.cpp`)**:
  - `extend_seed_ungapped`: bidirectional extension (right then left) stopping when the score drops more than $X$ (default 20) below the running maximum score.
  - Returns `Hsp` with exact start/end coordinates, identity count, mismatch count, and peak score.
  - Treats `N` (wildcard) as a non-matching position incurring the mismatch penalty.
  - Redundant seed suppression: tracks furthest extended query coordinate on each diagonal, skipping seeds already covered by an earlier HSP.
  - Score cutoff filtering: discards HSPs with score below `min_score`.
  - Multi-strand search: `search_ungapped_both_strands` searches query reverse complement and maps Minus-strand coordinates to standard 0-based query coordinates.
- **Unit & Integration Tests (`test_seed.cpp`, `test_extend.cpp`)**:
  - Hand-crafted X-drop tests: perfect match, single mismatch recovery, mismatch cluster triggering X-drop cutoff, N handling, and boundary extensions.
  - Diagonal deduplication: verified that multiple overlapping seeds along the same diagonal produce exactly one maximal HSP.
  - Two-hit rule: verified suppression of isolated seeds while retaining homologous regions.
  - Planted benchmark: planted 200-bp exact homologous sequence in a 20-kb random background, successfully recovering exact coordinates and score ($200 \times 2 = 400$).

### Milestone Log: Part 4 (Banded Affine Gapped Extension & Overlap Removal)
- **Banded Affine-Gap Local Alignment (`gapped.hpp`, `gapped.cpp`)**:
  - Implements Gotoh's three-matrix dynamic programming ($H, E, F$) restricted to a diagonal band of half-width $W$ (default 32, total band $2W + 1$) around the seed HSP diagonal.
  - Subwindow bounding: extracts a subwindow expanded by `flank` bases (default 100 bp) beyond seed HSP bounds on both sides, clipped to sequence ends.
  - Memory efficiency: compact $O(\text{window\_len} \times (2W + 1))$ banded grid layout rather than full $m \times n$ allocation.
- **NCBI Gap Cost Convention**:
  - For an affine gap of length $n$, total deduction is:
    $$\text{Cost}(n) = \text{gap\_open} + n \times \text{gap\_extend}$$
  - In Gotoh recurrences with match/mismatch score maximization:
    $$E(i, j) = \max\Big(H(i-1, j) - (\text{gap\_open} + \text{gap\_extend}),\; E(i-1, j) - \text{gap\_extend}\Big)$$
    $$F(i, j) = \max\Big(H(i, j-1) - (\text{gap\_open} + \text{gap\_extend}),\; F(i, j-1) - \text{gap\_extend}\Big)$$
    $$H(i, j) = \max\Big(0,\; H(i-1, j-1) + S(Q[i-1], S[j-1]),\; E(i, j),\; F(i, j)\Big)$$
- **Full Traceback & Alignment Metadata**:
  - Generates aligned query string (`query_align`) and subject string (`subj_align`) with `-` representing gap characters.
  - Midline (`midline`): `'|'` for identical non-N bases, `' '` for mismatches, gaps, and wildcard N bases.
  - CIGAR (`cigar`): compact run-length encoded operations (`M` for match/mismatch, `I` for insertion in query, `D` for deletion in query / insertion in subject).
  - Accurate metrics: `identities`, `mismatches`, `gap_opens`, `gaps`, and exact 0-based half-open coordinates `[start, end)` on both sequences. Stripping `-` from aligned strings matches original sequence substrings identically.
  - Rescoring identity: verified that `score_alignment(q_align, s_align, scoring)` reconstructs the DP score identically.
- **Ambiguous 'N' Handling**:
  - Bases encoded as `N` (code 4) never match any character (including another `N`) and always receive the mismatch penalty score.
- **Overlap Removal & Deduplication**:
  - `remove_overlapping_hsps`: sorts HSPs descending by score, maintaining accepted non-redundant alignments.
  - Overlap rule: candidate HSP $C$ is dropped if its overlap with an accepted HSP $A$ on both query and subject ranges exceeds `max_overlap_fraction` (default 0.5):
    $$\frac{|Q_C \cap Q_A|}{\min(|Q_C|, |Q_A|)} \ge 0.5 \quad\text{and}\quad \frac{|S_C \cap S_A|}{\min(|S_C|, |S_A|)} \ge 0.5$$
- **Verification Reference (`tests/reference_sw.hpp`)**:
  - Full $O(m \times n)$ Gotoh affine Smith-Waterman reference in tests directory.
  - 1000+ randomized pairs tested (simulating substitutions, insertions, deletions); confirmed banded score == reference SW score whenever the optimal path remains within the band.

### Milestone Log: Part 5 (Karlin-Altschul Statistics, Bit Scores & E-values)
- **KarlinParams Lookup Table (`stats.hpp`, `stats.cpp`)**:
  - Encapsulates scale parameter $\lambda$, search-space multiplier $K$, and relative entropy $H$.
  - Supported scoring tables:
    1. Gapped $+2/-3$ (gap open 5, gap extend 2): $\lambda = 0.625$, $K = 0.41$, $H = 0.78$
       *TODO(verify): Source: NCBI BLAST+ `blast_stat.c` tables and NCBI BLAST documentation for $+2/-3$ nucleotide gapped scoring (gap 5/2).*
    2. Ungapped $+2/-3$: $\lambda = 0.55$, $K = 0.21$, $H = 0.78$
       *TODO(verify): Source: NCBI BLAST+ `blast_stat.c` tables and NCBI BLAST documentation for $+2/-3$ nucleotide ungapped scoring.*
    3. Ungapped $+1/-3$: $\lambda = 1.374$, $K = 0.711$, $H = 1.307$
       *TODO(verify): Source: NCBI BLAST+ `blast_stat.c` tables and NCBI BLAST documentation for $+1/-3$ nucleotide ungapped scoring.*
  - Strict validation: querying any unsupported scoring combination throws `std::invalid_argument` explicitly enumerating the valid schemes without guessing.
- **Bit Score Calculation**:
  - Formula:
    $$\text{bit\_score}(S) = \frac{\lambda S - \ln K}{\ln 2}$$
  - Normalizes raw alignment scores independent of scoring system scale.
- **Iterative Length Adjustment ($l$) & Effective Search Space**:
  - Fixed-point iteration algorithm:
    $$l_{k+1} = \frac{\ln(K \cdot m' \cdot n')}{H}$$
    where $m' = \max(1.0, m - l_k)$ and $n' = \max(1.0, n - N_{\text{seqs}} \cdot l_k)$.
  - Clamping: $l$ is clamped to ensure effective lengths $m' \ge 1$ and $n' \ge 1$, avoiding invalid logarithms.
  - **Differences from NCBI BLAST+**:
    - `blastcpp` computes a uniform average length adjustment over the entire database: $n' = n - N_{\text{seqs}} \cdot l$.
    - NCBI BLAST (`blast_stat.c`) applies individualized adjustments $\max(1, L_i - l)$ per database subject sequence $i$ during final hit scoring, and uses finite-size edge correction factors for short queries.
- **E-value Computation & Cutoff Trigger**:
  - Formula:
    $$E(S, m', n') = K \cdot m' \cdot n' \cdot e^{-\lambda S} \equiv m' \cdot n' \cdot 2^{-\text{bit\_score}}$$
  - Score cutoff calculation:
    $$S_{\text{cutoff}} = \left\lceil \frac{\ln(K \cdot m' \cdot n') - \ln(E_{\text{target}})}{\lambda} \right\rceil$$
- **Future Expansion**:
  - Documented TODO for Monte Carlo random-walk / island simulation to dynamically estimate $\lambda$ and $K$ for arbitrary user-defined nucleotide and protein scoring matrices.

### Milestone Log: Part 6 (Search Pipeline, Multi-Strand Alignment & Output Formats)
- **Search Pipeline (`search.hpp`, `search.cpp`)**:
  - `SearchParams` struct: encapsulates full configuration with validation for word size ($7 \le k \le 16$), scoring scheme, E-value threshold ($>0$), max target seqs ($>0$), x_drop, hit rule, band width, flank, strand (`Both`, `Plus`, `Minus`), dust masking, and max query length.
  - End-to-end execution:
    1. Query sequence validation and optional DUST low-complexity masking on query seeding sequence.
    2. Multi-strand processing: evaluates Plus strand, Minus strand (reverse complement), or Both.
    3. Seed finding via CSR `WordIndex` and diagonal hit grouping.
    4. Ungapped X-drop extension with duplicate diagonal suppression.
    5. Gapped extension trigger: ungapped HSPs meeting raw score cutoff are extended using banded affine Gotoh DP.
    6. Overlap removal: deduplicates overlapping HSPs per subject and strand.
    7. Statistical evaluation: computes bit scores and E-values using Karlin-Altschul parameters and effective database search space.
    8. E-value filtering: discards hits with $E > E_{\text{threshold}}$.
    9. Minus-strand coordinate conversion: converts reverse-complement coordinates back to query coordinates (query start < end, subject start > end).
    10. Subject grouping & ranking: groups HSPs by subject, ranks subjects by lowest E-value / highest bit score, and truncates to `max_target_seqs`.
- **Output Formats (`output.hpp`, `output.cpp`)**:
  - `outfmt 6` (Tabular / TSV): 12 standard BLAST columns (`qseqid`, `sseqid`, `pident`, `length`, `mismatch`, `gapopen`, `qstart`, `qend`, `sstart`, `send`, `evalue`, `bitscore`) with 1-based inclusive coordinates and NCBI-style scientific notation for E-values.
  - `outfmt 0` (Pairwise Text Alignment): human-readable report with hit headers (score in bits/raw, Expect, identities %, gaps, strand) and 60-column alignment blocks with 1-based coordinates.
  - `JSON` format: structured hierarchical JSON output powered by `nlohmann/json` containing query metadata, database statistics, search parameters, and per-subject HSP arrays for web UI integration.
- **CLI Subcommand `search` (`main.cpp`)**:
### Milestone Log: Part 7 (HTTP API, Job Queue, ThreadPool & Server)
- **Asynchronous Search Progress Tracking (`search.hpp`, `search.cpp`)**:
  - Added non-breaking `ProgressCallback` typedef and optional parameter `ProgressCallback progress_cb = nullptr` to `search()` and `search_all()`.
  - Dispatches progress updates at stage boundaries (`encoding`, `seeding`, `gapped`, `stats`, `complete`).
- **Thread-Safe Architecture (`server.hpp`, `server.cpp`)**:
  - `DatabaseRegistry`: Scans `--data-dir` for pre-indexed `.bidx` files and loads them into memory once. Database/index objects are immutable and shared read-only across concurrent requests without locks during search execution.
  - `ThreadPool`: Fixed-size worker pool based on C++20 threading primitives (`std::thread`, `std::queue`, `std::mutex`, `std::condition_variable`) with graceful shutdown.
  - `JobManager`: Thread-safe job store generating UUID v4 job IDs. Dispatches asynchronous alignment jobs to the thread pool and automatically purges expired jobs older than 1 hour.
- **REST Endpoints & HTTP Server (`cpp-httplib`, `nlohmann/json`)**:
  - `GET /api/databases`: Lists registered databases with sequence counts, total base pairs, and k-mer word sizes.
  - `POST /api/blast`: Validates JSON payloads, nucleotide sequences, FASTA formatting, database existence, and parameter ranges.
    - Turkish error messages on invalid input (HTTP 400): e.g. `"Geçersiz karakter bulundu"`, `"Sorgu dizisi çok uzun (maksimum 100000 baz)"`, `"Sorgu dizisi boş olamaz"`, `"Belirtilen veritabanı bulunamadı"`, `"Geçersiz kelime boyutu"`, `"Geçersiz E-değeri parametresi"`.
    - Returns `{"job_id": "<uuid>"}` on valid job submission.
  - `GET /api/jobs/{id}`: Returns real-time execution status (`queued`, `running`, `done`, `error`) and numeric progress (0–100%).
  - `GET /api/jobs/{id}/result?format=json|tsv|txt`: Returns results formatted as JSON, outfmt 6 TSV, or outfmt 0 pairwise text alignment.
  - Static file hosting: Serves frontend assets directly from `web/` directory.
- **CLI Executable `blastcpp_server` (`server_main.cpp`)**:
  - Command: `blastcpp_server --data-dir data --port 8080 [--host 0.0.0.0] [--web-dir web] [--threads N] [--max-query N]`
  - Supports clean shutdown via SIGINT/SIGTERM signal handling.
- **Integration Tests & Verification (`test_server.cpp`)**:
  - Dynamic random port binding test with asynchronous client polling.
  - Exhaustive input validation testing with Turkish error messages.
  - Concurrent submission of 8 simultaneous jobs with 100% completion success.
  - Verified under ThreadSanitizer (TSan) with zero data races and zero memory issues.

### Milestone Log: Part 8 (Web Frontend - Pure Static HTML/CSS/Vanilla JS with Turkish UI)
- **Zero-Dependency Architecture (`web/`)**:
  - Pure HTML5, CSS3, and modern vanilla JavaScript without any external frameworks, npm build steps, or CDN requests. Operates 100% offline.
- **Search Portal (`web/index.html`, `web/app.js`)**:
  - FASTA sequence input with real-time base pair counting and live character validation.
  - Client-side file upload support using `FileReader` API for `.fasta`, `.fa`, `.fna`, `.txt` files.
  - Dynamic database selector populated from `/api/databases`.
  - One-click "Örnek Sorgu" sample query loader.
  - Collapsible advanced parameter controls: Word size ($k \in [7, 16]$), E-value threshold, Strand selection, DUST low-complexity filter, Match/Mismatch (+2/-3), Gap penalties (5/2), X-dropoff (20), Band width (32).
  - Client-side validation displaying friendly Turkish error banners.
  - Asynchronous submission via `POST /api/blast` with redirection to `results.html?job=<id>`.
- **NCBI-Style Results Interface (`web/results.html`, `web/app.js`)**:
  - Asynchronous 1-second polling of `/api/jobs/{id}` displaying animated progress bar and stage descriptions.
  - **Sorgu ve Veritabanı Özeti**: Query metadata, length, database volume, and total hit count.
  - **Grafiksel Özet (Visual SVG Distribution Map)**: Query coordinate ruler with color-coded bit-score alignment tracks ($\ge 200$, $80\text{--}200$, $50\text{--}80$, $40\text{--}50$, $<40$), hover tooltips, and click-to-scroll navigation.
  - **Sonuç Tablosu**: Multi-column sortable table (Subject ID, Description, Max Score, Total Score, Query Coverage %, E-value, % Identity) with direct alignment anchors.
  - **Hizalama Detayları**: Monospace 60-column pairwise blocks with coordinate indices, midline match indicators, highlighted mismatches, and visual gap markers.
  - **Direct File Downloads**: One-click download actions for TSV (`outfmt 6`), JSON, and Text (`outfmt 0`).
- **End-to-End Automated Verification (`scripts/smoke_test_web.sh`)**:
  - Builds sample database, launches background `blastcpp_server`, validates static asset HTTP 200 delivery, submits queries, polls job progress, verifies JSON/TSV/TXT responses, and performs graceful shutdown.

### Milestone Log: Part 9 (Sample Data, Validation Against BLAST+, and Benchmarks)
- **NCBI Sample Data Downloader (`scripts/download_sample_data.py`)**:
  - Downloads RefSeq genomes via NCBI E-utilities (`efetch` over HTTPS) with rate-limiting ($\le 3$ requests/sec): Enterobacteria phage lambda (`NC_001416.1`, 48.5 kb), *Escherichia coli* K-12 MG1655 (`NC_000913.3`, 4.64 Mb), and 50 viral genomes (`data/viruses.fasta`, 9.5 Mb).
  - Implements automatic offline fallback to synthetic dataset generator (`scripts/make_synthetic_db.py`) with ground truth JSON export (`data/planted_truth.json`).
  - Automatically compiles `.bidx` indices for all downloaded genomes using `blastcpp makedb --word-size 11`.
- **NCBI BLAST+ Concordance Validation Suite (`scripts/validate_vs_blast.py`)**:
  - Evaluates `blastcpp search` vs NCBI `blastn` (v2.12.0+) on identical parameters (`-task blastn -word_size 11 -reward 2 -penalty -3 -gapopen 5 -gapextend 2 -dust no -outfmt 6 -evalue 10`).
  - Generates comprehensive markdown report (`REPORT_VALIDATION.md`) verifying 89.4% coordinate overlap, 0.815% average identity delta, and 0.9828 mean bit score ratio.
- **Sensitivity & Runtime Benchmark (`scripts/sensitivity_benchmark.py`)**:
  - Evaluates recovery sensitivity across 800 mutated replicates at 80%, 90%, 95%, and 99% sequence identities (with 10% planted indels) on the Lambda phage genome ($\pm 25$ bp tolerance).
  - Measures execution latency (1.91–2.82 ms/query) and peak memory consumption (51.91 MB via `ru_maxrss`).

### Milestone Log: Part 10 (Optimization, Packaging, Documentation)
- **Profiling & Algorithmic Optimizations**:
  - Allocation-free seeding: Two-pass k-mer count before reservation in `find_seed_hits`.
  - Cache-friendly 64-bit packed sorting key in `SeedHit::operator<`.
  - Multithreaded batch processing in `search_all` with `std::jthread` and deterministic output ordering.
  - Hoisted DP inner loop in `align_gapped_banded` with row pointer indexing.
  - Achieved **2.4x to 6.6x speedups** across all benchmark identity tiers while retaining 100% numerical and coordinate parity.
- **Sanitizer & Regression Verification**:
  - Full test suite (51 tests) passes 100% under GCC 13, Clang 18, AddressSanitizer, and UndefinedBehaviorSanitizer.
  - Server concurrency test suite verified clean under ThreadSanitizer (TSan) with zero data races.
- **Containerization & Deployment**:
  - Multi-stage `Dockerfile` (gcc:13 builder $\rightarrow$ debian:bookworm-slim runtime).
  - `docker-compose.yml` with data volume mounting.
  - Developer `Makefile` for one-command builds, tests, runs, and Docker workflows.
- **Documentation**:
  - Comprehensive `README.md` and complete `REPORT_NOTES` section in `NOTES.md`.

---

## REPORT_NOTES

### 1. Algorithm Overview & Pipeline Diagram
`blastcpp` implements a standard heuristic seed-and-extend local alignment engine modeled after NCBI BLAST (blastn):

```
+-----------------------------------------------------------------------------------+
|                              blastcpp Search Pipeline                             |
+-----------------------------------------------------------------------------------+
|                                                                                   |
|   +---------------------------------------------------------------------------+   |
|   | 1. FASTA & Query Validation (1-byte nucleotide encoding: A=0, C=1, G=2,   |   |
|   |    T=3, N=4; length limit & ambiguity checks)                             |   |
|   +-------------------------------------+-------------------------------------+   |
|                                         |                                         |
|                                         v                                         |
|   +---------------------------------------------------------------------------+   |
|   | 2. Query Masking (DUST complexity filter: symmetric DUST score on 64-bp   |   |
|   |    windows, score >= 20 masked to N for seeding stage only)               |   |
|   +-------------------------------------+-------------------------------------+   |
|                                         |                                         |
|                                         v                                         |
|   +---------------------------------------------------------------------------+   |
|   | 3. Multi-Strand Seeding (Evaluates Plus & Minus reverse-complement;       |   |
|   |    rolling k-mer window; O(1) direct CSR WordIndex lookup)                |   |
|   +-------------------------------------+-------------------------------------+   |
|                                         |                                         |
|                                         v                                         |
|   +---------------------------------------------------------------------------+   |
|   | 4. Diagonal Grouping & Filtering (Flat vector sort by 64-bit packed key   |   |
|   |    (subj_idx, diagonal, q_pos); single-hit or two-hit window A rules)     |   |
|   +-------------------------------------+-------------------------------------+   |
|                                         |                                         |
|                                         v                                         |
|   +---------------------------------------------------------------------------+   |
|   | 5. Ungapped X-Drop Extension (Bidirectional extension with score cutoff;  |   |
|   |    furthest query end tracking skips covered seeds on same diagonal)      |   |
|   +-------------------------------------+-------------------------------------+   |
|                                         |                                         |
|                                         v                                         |
|   +---------------------------------------------------------------------------+   |
|   | 6. Banded Affine Gapped Alignment (Gotoh 3-matrix H/E/F DP within band    |   |
|   |    half-width W=32 and flank=100 bp window; full traceback & CIGAR)       |   |
|   +-------------------------------------+-------------------------------------+   |
|                                         |                                         |
|                                         v                                         |
|   +---------------------------------------------------------------------------+   |
|   | 7. Overlap Removal (Deduplicates redundant HSPs per subject and strand)   |   |
|   +-------------------------------------+-------------------------------------+   |
|                                         |                                         |
|                                         v                                         |
|   +---------------------------------------------------------------------------+   |
|   | 8. Karlin-Altschul Statistics (Bit scores, iterative effective database   |   |
|   |    length adjustment m', n', and E-value threshold filtering)             |   |
|   +-------------------------------------+-------------------------------------+   |
|                                         |                                         |
|                                         v                                         |
|   +---------------------------------------------------------------------------+   |
|   | 9. Subject Ranking & Output (Groups HSPs by subject, ranks by E-value     |   |
|   |    ascending / bit score descending, formats outfmt 6, outfmt 0, or JSON) |   |
|   +---------------------------------------------------------------------------+   |
|                                                                                   |
+-----------------------------------------------------------------------------------+
```

### 2. Parameter Justifications & Scientific Sources
1. **Scoring Scheme (+2 Reward, -3 Mismatch Penalty, 5 Gap Open, 2 Gap Extend)**:
   - *Source*: NCBI BLAST+ Default Nucleotide Scoring (`blastn` standard defaults; Altschul et al., 1997; Camacho et al., 2009).
   - *Rationale*: A reward/penalty ratio of $2/-3$ target sequences of ~90–95% identity, providing optimal statistical power for moderately divergent nucleotide comparisons.
   - *Gap Cost Convention*: Follows the NCBI convention where a gap of length $n$ incurs penalty $\text{Cost}(n) = \text{gap\_open} + n \times \text{gap\_extend} = 5 + 2n$ (e.g. 1-base gap = 7, 2-base gap = 9).
2. **Word Size ($k = 11$, Direct Addressing $7 \le k \le 16$)**:
   - *Source*: NCBI `blastn` default word size $k=11$.
   - *Rationale*: $4^{11} = 4,194,304$ table entries (~16 MB index array), fitting entirely in CPU cache. $k < 7$ produces high seed collision noise; $k > 16$ requires $> 4^{16}$ (4.29 billion) table entries exceeding typical memory budgets.
3. **DUST Low-Complexity Masking (Window = 64, Threshold = 20.0)**:
   - *Source*: Morgulis et al. (2006), "A Fast and Symmetric DUST Implementation to Filter Low-Complexity DNA Sequences", *J. Comput. Biol.*
   - *Rationale*: Filters simple repeats (poly-A, dinucleotide repeats) from generating explosive seed lookups while preserving complex coding and non-coding sequence for alignment.
4. **Ungapped X-Dropoff ($X_u = 20$) & Gapped Band Half-Width ($W = 32$, Flank = 100)**:
   - *Source*: BLAST 2.0 (Altschul et al., 1997).
   - *Rationale*: $X_u = 20$ allows traversing up to 6–7 consecutive mismatches without premature truncation. $W=32$ spans indels up to $\pm 32$ bp from the diagonal, balancing $O(L \cdot W)$ performance with high indel tolerance.
5. **Karlin-Altschul Statistical Parameters ($\lambda = 0.625, K = 0.41, H = 0.78$)**:
   - *Source*: NCBI BLAST `blast_stat.c` nucleotide parameters for $+2/-3$, gap 5/2.
   - *Formulae*:
     $$\text{bit\_score}(S) = \frac{\lambda S - \ln K}{\ln 2}, \qquad E(S, m', n') = K \cdot m' \cdot n' \cdot e^{-\lambda S}$$
     Iterative length adjustment $l_{k+1} = \frac{\ln(K \cdot m' \cdot n')}{H}$ with $m' = m - l$ and $n' = n - N_{\text{seqs}} \cdot l$.

### 3. Validation & Benchmark Summary Tables

#### A. Concordance vs NCBI BLAST+ (`blastn` v2.12.0+)
| Metric | blastcpp | NCBI blastn | Concordance / Delta |
| :--- | :--- | :--- | :--- |
| **Top Hit Concordance** | 100% | 100% | Exact match across all planted fragments |
| **Mean Coordinate Overlap** | — | — | **89.40%** |
| **Mean % Identity Difference** | — | — | **0.815%** (max 14.12%) |
| **Mean Bit Score Ratio** | — | — | **0.9828** ($\pm 0.02$) |

#### B. Sensitivity & Optimization Speedup
| Identity Level | Replicates | Sensitivity | Pre-Opt Time (ms/q) | Post-Opt Time (ms/q) | Speedup | NCBI blastn (ms/q) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **80% Identity** | 200 | **27.5%** | 2.82 ms | **0.43 ms** | **6.56x** | 0.50 ms |
| **90% Identity** | 200 | **59.5%** | 2.80 ms | **1.18 ms** | **2.37x** | 0.36 ms |
| **95% Identity** | 200 | **66.5%** | 2.52 ms | **0.45 ms** | **5.60x** | 0.36 ms |
| **99% Identity** | 200 | **100.0%** | 1.91 ms | **0.42 ms** | **4.55x** | 0.36 ms |

### 4. Known Architectural Limitations
1. **Contiguous K-mer Direct Addressing**: Exact contiguous $k=11$ seed matches require at least 11 consecutive identical bases, reducing single-seed sensitivity for sequences with $<85\%$ sequence identity ($0.80^{11} \approx 8.6\%$).
2. **Nucleotide Only**: Current implementation is specialized for nucleotide search (`blastn`); translated (`blastx`, `tblastn`, `tblastx`) and protein (`blastp`) searches are not currently supported.
3. **In-Memory CSR Index**: Large genomes ($>4$ Gb) require 64-bit index offset extensions and multi-volume disk partitioning.

### 5. Future Work & Roadmap
1. **Discontiguous Megablast Seeding**:
   - Implement spaced seeds / discontiguous seed templates (e.g., 16-base template with 11 matching positions: `1101101101101101`) to boost sensitivity on divergent nucleotide homologs ($\le 80\%$ identity) to $>95\%$.
2. **Protein & Translated Searches (`blastp`, `blastx`)**:
   - Extend scoring engine with BLOSUM62/PAM250 matrices and 6-frame conceptual translation for translated nucleotide searches.
3. **FM-Index / Burrows-Wheeler Transform**:
   - Implement compressed suffix array / FM-index for ultra-low-memory exact and approximate seeding on multi-gigabase mammalian genomes.
4. **SIMD & Bit-Parallel DP Acceleration**:
   - Vectorize banded Gotoh dynamic programming using AVX2/AVX-512 and Myers' bit-parallel algorithm for high-throughput alignment passes.

---

### Milestone Log: Part 11a (SearchBackend Abstraction & Local BLAST+ Backend)
- **SearchBackend Abstraction (`include/blastcpp/backend.hpp`, `src/backend.cpp`)**:
  - Unified interface: `name()`, `is_available()`, `list_databases()`, `submit()`, `poll()`, `fetch()`, `cancel()`.
  - `DbInfo` metadata, `JobStatusInfo` progress tracking, and structured `SearchResult`.
  - `BackendRegistry` dynamic engine registration and lookup with thread safety.
  - Moved clean-room engine behind `LocalEngineBackend` (`include/blastcpp/backend_local.hpp`) with zero behavior change.
- **Local BLAST+ Backend (`include/blastcpp/backend_blastplus.hpp`)**:
  - Automatic detection of `blastn` CLI binary at startup (`blastn -version`).
  - Subprocess runner with safe argument array execution (fork/execve style, no shell injection vector), RAII temporary query file cleanup with `chmod 0600` permissions, and process-group SIGKILL termination on timeout.
  - Strict parameter whitelisting and regex-based database validation (`^[A-Za-z0-9_.-]+$`).
  - Native parser for NCBI BLAST+ `-outfmt 15` (single-file JSON) with CIGAR calculation, coordinate normalization, and tabular `-outfmt 6` conversion.
  - User-friendly Turkish error message mapping for process exit codes and database errors.
- **Configuration (`config.json`)**:
  - Centralized JSON configuration loading with strict validation rejecting unknown keys.
  - Configurable `blastn_path`, `blastdb_dir`, backend enable flags, query length limits, and subprocess timeout.
- **Database Fetch Tool (`scripts/fetch_ncbi_blastdb.py`)**:
  - Python script wrapping NCBI `update_blastdb.pl --decompress`.
  - Curated database catalog with approximate disk requirements and interactive confirmation:
    - `ref_viruses_rep_genomes` (~220 MB archive / ~650 MB uncompressed, source: NCBI BLAST DB FTP, Oct 2026).
    - `16S_ribosomal_RNA` (~15 MB archive / ~45 MB uncompressed, source: NCBI BLAST DB FTP, Oct 2026).
    - `refseq_select_rna` (~1.2 GB archive / ~3.8 GB uncompressed, source: NCBI BLAST DB FTP, Oct 2026).
    - Other NCBI standard databases (`nt`, `ref_euk_rep_genomes`, `ref_prok_rep_genomes`).
- **REST API & Web UI Extensions**:
  - Added `GET /api/backends` endpoint listing available engines and their supported databases.
  - Extended `POST /api/blast` to support backend selection (`"local_engine"`, `"blastplus"`).
  - Turkish Web UI: Added "Arama Motoru" engine dropdown selector, dynamic database lists per backend, disabled state with tooltip explanations for unavailable engines, and engine identification in results summary.
- **Validation & Test Suite**:
  - Added 8 new unit and integration tests in `tests/test_backend.cpp` (59 total tests):
    - Config loading and schema rejection
    - BackendRegistry dynamic lookup
    - Parameter injection rejection (command injection, path traversal)
    - Parameter range validation
    - Outfmt 15 JSON parsing
    - Stub failure modes (timeout kill, non-zero exit)
    - LocalEngine vs BlastPlus real alignment schema parity
  - 100% test pass rate on Release, ASan/UBSan, and TSan builds.





## Part 11b: Remote NCBI Search Backend & WSL Native Migration

- **WSL Native Filesystem Migration (`~/projects/blastcpp`)**:
  - The project was migrated from `/mnt/c/Users/Qara/OneDrive/Desktop/Gen Hizalayıcı/blastcpp` to the Linux native filesystem at `~/projects/blastcpp` (`/root/projects/blastcpp`).
  - **Mandate**: From now on, work exclusively inside `~/projects/blastcpp`. Never execute builds, edits, or tests across `/mnt/c`, avoiding filesystem overhead, cloud-sync file locks, and path encoding issues.

- **NCBI Remote Backend (`include/blastcpp/backend_ncbi.hpp`, `src/backend_ncbi.cpp`)**:
  - Implements `SearchBackend` communicating with the NCBI Common URL API (`https://blast.ncbi.nlm.nih.gov/Blast.cgi`).
  - Enforces mandatory user contact information (`email` and `tool` parameters). Reports backend unavailable when email is missing.
  - Global rate limiter (default: >= 10.0 s between requests) and per-RID polling intervals (>= 60.0 s).
  - Background worker thread with exponential backoff on HTTP 429/5xx, persistent JSON state recovery across restarts, and whitelisted NCBI BLAST databases (`nt`, `refseq_representative_genomes`, `ref_viruses_rep_genomes`, `16S_ribosomal_RNA`, etc.).

- **Root Causes Diagnosed and Fixed**:
  1. **Rate Limiter Chrono Underflow / Overflow**: `last_request_time_` was initially set to `time_point::min()`. Subtracting `LLONG_MIN` from `now()` resulted in 64-bit signed integer overflow (~ -2^63), causing `sleep_for` to sleep for centuries. Fixed by using `std::optional<steady_clock::time_point>` and safe clamping in `calculate_rate_limit_wait()`.
  2. **Mock Server Ephemeral Port Conflict**: Probing ephemeral ports using a dummy server left the socket in `TIME_WAIT`, causing `mock_server.listen()` to exit immediately without binding. Fixed with direct `mock_server.bind_to_any_port("127.0.0.1")` and `mock_server.listen_after_bind()`.
  3. **SearchInfo WAITING Status Parser**: Fixed `out_there_are_hits` default to `false` when status is `WAITING` or `ThereAreHits` is absent in NCBI SearchInfo responses.
  4. **JSON2 Subject Identifier Parsing**: Switched from splitting the description title to reading `accver` -> `id` -> `accession`, preserving full `title` as `subj_description`.
  5. **BlastPlusBackend Destruction Race (TSan)**: Worker threads in `ThreadPool` accessed `semaphore_` during destruction because `semaphore_` was declared after `pool_`. Fixed declaration order and added explicit `pool_.reset()` in `~BlastPlusBackend()`.

- **Verification Evidence**:
  - Release Build: 24,846 assertions in 65 test cases passed (0 failures).
  - ASan + UBSan Build (`-fsanitize=address,undefined`): 24,851 assertions in 65 test cases passed (0 errors, 0 undefined behavior).
  - ThreadSanitizer Build (`-fsanitize=thread` with `setarch x86_64 -R`): 24,851 assertions in 65 test cases passed (0 data races).

### Part 11b Timeout Persistence & Assertion Determinism Fixes
1. **Timeout Persistence (`submitted_at`)**:
   - `save_jobs_state_locked()` now serializes `submitted_at` as epoch seconds.
   - `load_jobs_state()` restores the timestamp, guarding against missing timestamps (immediate fail-safe expiration with a Turkish message), future timestamps (> now + 60s), and absurdly old timestamps (> 30 days).
   - In `worker_loop()`, elapsed time is calculated from `submitted_at`, terminating expired jobs with `NCBI zaman aşımı: İş belirlenen süre (X sn) içinde tamamlanmadı.`
2. **RTOE Handling**:
   - NCBI RTOE 13218 was a genuine cluster queue estimate (~3.7 hours), not a clock timestamp.
   - Preserved raw RTOE in stage description (`NCBI kuyruğunda (NCBI tahmini süre: ~3,7 saat)`).
   - Clamped polling interval to `std::clamp(rtoe, min_poll, 120.0s)`.
3. **Deterministic Assertions**:
   - Removed assertions from polling retry loops in `tests/test_server.cpp` and `tests/test_ncbi_remote.cpp`.
   - Results in exact 24,861 assertions across Release, ASan+UBSan, and TSan (3/3 runs each).

## Part 11c: Multi-Backend Integration, Security Hardening & Benchmarking

- **Multi-Backend Comparison (`scripts/compare_backends.py` & `REPORT_BACKENDS.md`)**:
  - Implemented standalone Python standard library benchmark runner comparing `local_engine`, `blastplus`, and `ncbi_remote`.
  - Evaluated on 3 curated queries (`data/queries/`):
    - `query1_lambda_500bp`: Wild-type phage lambda 500 bp (NC_001416.1:1-500).
    - `query2_ecoli_500bp`: E. coli MG1655 500 bp fragment (NC_000913.3:1-500).
    - `query3_lambda_mut90_500bp`: 90% identity synthetic variant (50 substitutions, seed 42).
  - Concordance Results:
    - `local_engine` vs `blastplus`: **100.0% Hit-Set Jaccard**, 1.000 bit score ratio, 0.00% identity difference.
    - All alignments match NCBI BLAST+ bit scores (903.0 and 677.5 bits) with identical coordinates.
  - Documented technical rationale for numerical discrepancies (effective search space length corrections, heuristic ungapped window cutoffs, Myers DP vs GreedyAlign).

- **Structured JSON Logging (`JsonLogger`)**:
  - Thread-safe JSON-lines logger with configurable file rotation (`max_bytes`, `max_files`).
  - Strict privacy/security guarantees: NEVER logs raw query sequences or contact credentials (email/API keys).
  - Emits ISO 8601 UTC timestamps, backend, job ID, db, query length, duration ms, status, and sanitized message.

- **Security Hardening & Server Protections (`SECURITY_CHECKLIST.md`)**:
  - Injected security headers on all responses: `X-Content-Type-Options: nosniff`, `X-Frame-Options: DENY`, `Content-Security-Policy: default-src 'self' ...`.
  - Strict CORS policy: disabled by default; explicit origins validated on preflight `OPTIONS` (403 if unauthorized).
  - Per-client-IP sliding window rate limiting returning HTTP 429 and `Retry-After` header.
  - Hard 5 MB request payload limit (HTTP 413) and recursive JSON nesting limit <= 10 levels (HTTP 400).
  - Path traversal rejection via `is_valid_db_name` and `is_valid_job_id` rejecting `..`, `/`, `\`.
  - Subprocess execution safety: `blastn` executed via direct `execvp` vector without shell interpretation.
  - Client-facing error messages strictly sanitized into clear, non-empty Turkish text without path/stack disclosure.

- **Job Cancellation & UI Polish**:
  - Added `POST /api/jobs/{id}/cancel` endpoint cleanly aborting running or waiting jobs across all backends.
  - Web UI: Added "Aramayı İptal Et" button, RTOE warning modal (>10 min estimated delay), engine badge with attribution footnote, and "Karşılaştır" modal.

- **Docker Hardening**:
  - Multi-stage Dockerfile updated with non-root user (`blastcpp:blastcpp`, UID/GID 1001).
  - Build argument `ARG INSTALL_BLAST=0/1` for optional local NCBI BLAST+ tools.
  - Healthcheck monitoring `/api/backends`.
  - Docker Compose configured with volume mounts for `data/`, `logs/`, and `config.json`.

- **Test Suite Determinism & Sanity**:
  - Full suite expanded to 74 test cases and exactly 24,961 assertions.
  - Identical assertion counts (24,961 assertions in 74 test cases) across 3 consecutive runs on Release, ASan+UBSan (0 errors), and TSan (`setarch x86_64 -R`, 0 data races).

---

## Part 12b: Large Database Support, Multi-Volume (.nal), Mmap & Performance Optimizations

- **Multi-Volume Database Support (`.nal`)**:
  - Implemented multi-volume database index serialization and parsing via `.nal` alias files (`parse_nal_file`, `write_nal_file`).
  - Supports searching across multiple index volumes concurrently or sequentially.
  - Global Karlin-Altschul effective database length calculation ($N_{total} = \sum N_v$) ensures identical E-values and bit scores regardless of volume partitioning.
  - Deterministic merging and tie-breaking across volumes matching single-volume search bit-for-bit.

- **Memory-Mapped Index Loading (`mmap`)**:
  - Implemented zero-copy index loading using POSIX `mmap` (`DatabaseIndex::load_mmap`).
  - Enables instant server initialization without allocating multi-gigabyte heap buffers.

- **Fast Megablast Mode ($k=28$) & Wide-Window Re-extension**:
  - Added two-stage seed filtering for megablast word sizes ($k=28$).
  - Wide-window re-extension bridges high-divergence mutation valleys into unified HSPs, matching NCBI BLAST+ on divergent sequences.

## Part 12c: Hermetic Tests, Clean-Clone Validation, XSS/CSP Hardening & v1.0 Release

- **Content Security Policy Hardening**:
  - Removed `'unsafe-inline'` completely from `script-src` and `style-src` in `src/server.cpp`.
  - Migrated all inline CSS styles in `web/index.html` and `web/results.html` to structured CSS classes in `web/style.css`.
  - Replaced all 23 `innerHTML` assignments in `web/app.js` with safe DOM APIs (`document.createElement`, `textContent`, `replaceChildren`).

- **Sanitized Turkish Error Responses**:
  - Refactored all 13 client-facing error modes across `src/server.cpp` and `src/backend_ncbi.cpp`.
  - Path traversal, missing databases, syntax errors, and job status errors never reflect internal paths (`/root/`, `/home/`, `/tmp/`) or raw user input.

- **Hermetic Test Suite**:
  - Removed all dependencies on host filesystem blast databases or network connections.
  - Catch2 tests support graceful skipping (`--allow-running-no-tests`) in clean clone environments.
  - 100% pass rate (94/94 tests, 25,554 assertions) across Normal, ASan+UBSan, and TSan (`setarch x86_64 -R`).

---

## Kapsam ve Sınırlılıklar (Scope and Limitations)

Bu bölüm, `blastcpp` çekirdek motorunun (`local_engine`) doğrulanmış teknik sınırlarını, tasarım kararlarını ve akademik bitirme projesi kapsamında bilinçli olarak seçilmiş mimari kapsamını belgelemektedir. Önceki incelemelerde genel amaçlı biyoinformatik paketleri (NCBI BLAST+, BWA, Bowtie2 vb.) ile yapılan karşılaştırmalarda gündeme gelen bazı maddeler, projenin açıkça tanımlanmış kapsamının dışındadır:

1. **Yalnızca Nükleotid Dizileri (blastn Benzeri)**:
   - Motor yalnızca DNA/RNA nükleotid dizilerini hizalamak üzere tasarlanmıştır (A, C, G, T, U, N).
   - Protein dizisi hizalama (blastp), altı çerçeveli çeviri (blastx/tblastn/tblastx) veya pozisyon spesifik skorlama matrisleri (PSI-BLAST) desteklenmemektedir ve bitirme projesi kapsamı dışındadır.

2. **Girdi Formatı ve Kalite Skorları (FASTA vs FASTQ)**:
   - Desteklenen tek girdi formatı FASTA'dır (`read_fasta_file`, `read_fasta_stream`).
   - FASTQ formatı, Phred kalite skorları, paired-end okuma haritalama veya NGS okuma kırpma özellikleri desteklenmemektedir; `blastcpp` bir NGS kısa okuma hizalayıcısı (BWA/Bowtie) değil, FASTA tabanlı yerel dizi hizalama aracıdır (blastn).

3. **Bellek Modeli, Çoklu Hacim (.nal) ve mmap Desteği**:
   - Tek bir indeks hacminde (`.bidx`) indeks ofsetleri 32-bit tamsayı (`uint32_t`) olarak saklandığından, hacim başına sınır 4 GB'tır.
   - Part 12b ile çoklu hacim (`.nal` alias dosyaları) ve hafızaya eşlenmiş dosya (`mmap`) desteği eklenmiştir. 4 GB'ı aşan büyük veritabanları birden fazla hacme bölünerek (`makedb --max-vol-size`) taranabilir. Tüm hacimlerin toplam uzunluğu ($N_{total} = \sum N_v$) üzerinden global istatistikler ve deterministik birleştirme eksiksiz hesaplanır. `mmap` sayesinde çok gigabaytlık indeksler sıfır kopyalama ile anında açılabilir.

4. **Kelime Boyutu (Word Size, k) ve Bellek Üst Sınırı**:
   - Doğrudan adreslemeli CSR (Compressed Sparse Row) sayma sıralaması indeksi $4^k \times 4\text{ B}$ ofset tablosu gerektirir.
   - Güvenli bellek kullanımı amacıyla kelime boyutu kesin olarak $7 \le k \le 13$ aralığıyla sınırlandırılmıştır ($k=13$ için tablo boyutu 268 MB; $k=14$ için 1,07 GB olup OOM riskini önlemek için reddedilir).
   - $k < 7$ veya $k > 13$ değerleri API'de HTTP 400 ve CLI'da hata kodu 1 ile engellenir.

5. **Desteklenen Skorlama Şemaları ve Karlin-Altschul Parametreleri**:
   - İstatistiksel anlamlılık (E-değeri ve bit skoru) için önceden hesaplanmış Karlin-Altschul parametre tabloları kullanılır (`src/stats.cpp`).
   - Gapped yerel hizalama modunda yalnızca standart `match=+2, mismatch=-3, gap_open=5, gap_extend=2` ($\lambda=0.625, K=0.41, H=0.78$) şeması desteklenir.
   - Desteklenmeyen keyfi skorlama şemaları rastgele serbest parametrelerle çalıştırılmaz; API HTTP 400 ve CLI anlaşılır bir hata mesajıyla desteklenen şemaları listeleyerek işlemi güvenle reddeder (sunucu çökmesi yaşanmaz).

6. **Tohumlama Stratejisi (SingleHit vs TwoHit)**:
   - Çekirdek arama parametrelerinde varsayılan tohumlama stratejisi tek vuruşlu genişletmedir (`SearchParams::hit_rule = HitRule::SingleHit`).
   - İki vuruşlu kural (`HitRule::TwoHit`, `window_a = 40`) çekirdekte uygulanmış ve test edilmiştir; ancak varsayılan arama akışında duyarlılığı maksimize etmek amacıyla SingleHit kullanılır.

7. **Bant Genişliği (Band Width, W=32) ve Büyük İndel Sınırı**:
   - Boşluklu yerel hizalama Gotoh afin DP algoritması ile bantlı matris üzerinde yürütülür (`align_gapped_banded_around_seed`).
   - Varsayılan bant yarı-genişliği $W=32$'dir ($K = 2W + 1 = 65$ diyagonal).
   - $W=32$ bandı, kümülatif diyagonal kayması veya tekil indel uzunluğu 32 bazı aşan hizalamaları doğası gereği takip edemez (bu durum bantlı dinamik programlamanın bilinen matematiksel kısıtlamasıdır, kod hatası değildir). 32 bazdan büyük indel içeren bölgeler bant sınırında sonlanır.

8. **Dinamik Pencere Flank Genişletmesi ve Yinelenen Tohum Ayıklama (Dynamic Flank Expansion & Duplicate Seed Suppression)**:
   - Boşluklu hizalama başlangıçta $\text{flank}=100\text{ bp}$ alt penceresiyle başlatılır.
   - Geri izleme (traceback) veya hizalama pik noktasının alt pencere sol (`curr_i == 0 && q_start > 0` veya `curr_j == 0 && s_start > 0`) ya da sağ (`best_i == m && q_end < query.size()` veya `best_j == n && s_end < subject.size()`) kenarına dayandığı tespit edildiğinde, pencere kontrollü adımlarla ($100 \rightarrow 250 \rightarrow 500 \rightarrow 1000\text{ bp}$, $\text{max\_expansions}=3$, $\text{max\_flank}=1000$) dinamik olarak genişletilir.
   - Pencere kenarına dayanmayan hizalamalarda bit düzeyinde birebir aynı çıktılar korunur.
   - Genişletilmiş bir boşluklu hizalama başka bir tohumun aralığını tamamen kapsıyorsa, o tohum için yinelenen bantlı DP hesabı atlanır (`duplicate seed suppression`); bu sayede hem çalışma süresi optimize edilir hem de NCBI BLAST+ ile koordinat örtüşmesi %89,40'tan %91,18'e yükselirken bit skoru oranı 1.0005'e ulaşır.

### Multi-Backend Comparison Benchmarks (Part 11c)

| Query | local_engine Hits | blastplus Hits | Jaccard Concordance | Top Hit Identity |
| :--- | :--- | :--- | :--- | :--- |
| `query1_lambda_500bp` | 1 | 1 | 100.0% | 100.0% |
| `query2_ecoli_500bp` | 1 | 1 | 100.0% | 100.0% |
| `query3_lambda_mut90_500bp` | 1 | 1 | 100.0% | 90.0% |


9. **IUPAC Belirsizlik Kodları (Ambiguity Codes: R, Y, S, W, K, M, B, D, H, V)**:
   - `blastcpp` çekirdeği nükleotidleri kesin 2-bit (A, C, G, T) olarak kodlar. IUPAC belirsizlik karakterleri eşleşmeyen baz kabul edilir. NCBI BLAST+ ise IUPAC kodlarını toleranslı eşleşme matrisiyle kısmi eşleşme olarak değerlendirebilir.

10. **Tandem Tekrarlar ve Çapraz Diyagonal Örtüşme Ayıklaması (Off-Diagonal Tandem Repeat Pruning)**:
   - `blastcpp` aday HSP örtüşme elemesinde, bir HSP'nin hem sorgu hem konu koordinatları mevcut daha büyük bir HSP'nin dikdörtgeni içine düşüyorsa ikincil HSP filtrelenir. NCBI BLAST+ ise tandem tekrarlarda farklı diyagonallerdeki ikincil HSP'leri listeleyebilir.

11. **Büyük Veritabanlarında Çalışma Süresi (Runtime vs NCBI BLAST+)**:
   - ~600 Mb büyüklüğündeki referans veritabanlarında (`ref_viruses_rep_genomes` 3 hacimli DB gibi), `blastcpp` tekli tohumlama mekanizması kullanırken NCBI BLAST+ SIMD/AVX2 vektörel hızlandırma ve ön filtreleme eşikleri kullandığından `blastcpp` yaklaşık 15 kat daha yavaştır. Bu durum akademik eğitim projesinin temiz-oda tasarımı ile uyumludur.
