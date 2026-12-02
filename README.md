# blastcpp: Modern C++20 Clean-Room BLAST Implementation (v1.0)

[![C++20](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://en.cppreference.com/w/cpp/20)
[![CMake](https://img.shields.io/badge/CMake-3.20%2B-brightgreen.svg)](https://cmake.org/)
[![Docker](https://img.shields.io/badge/Docker-Ready-blue.svg)](https://www.docker.com/)
[![Tests](https://img.shields.io/badge/Tests-171%2F171%20Passed-success.svg)](#testing--continuous-integration)
[![Sanitizers](https://img.shields.io/badge/Sanitizers-ASan%20%7C%20UBSan%20%7C%20TSan%20Clean-success.svg)](#testing--continuous-integration)
[![Version](https://img.shields.io/badge/Release-v1.0-brightgreen.svg)](#license)

**`blastcpp`** is an educational, production-hardened clean-room local nucleotide sequence alignment engine (blastn-style) written in modern C++20 for an undergraduate graduation thesis. It implements the complete seed-and-extend local alignment pipeline—direct-addressing CSR k-mer indexing, configurable single-hit (default) and two-hit ungapped extension with X-dropoff, Gotoh banded affine gapped dynamic programming, and Karlin-Altschul statistical significance modeling—without wrapping or depending on NCBI BLAST+.

In addition to the core search library and CLI tools, `blastcpp` provides a multi-backend search abstraction supporting the clean-room engine (`local_engine`), local NCBI BLAST+ binaries (`blastplus`), and the NCBI Common URL API (`ncbi_remote`), an asynchronous REST API job server, and a pure static, zero-dependency offline web frontend styled after the NCBI BLAST web interface with full Turkish localization.

---

## Table of Contents
1. [Key Features](#key-features)
2. [Architecture & Pipeline](#architecture--pipeline)
3. [Search Backend Architecture](#search-backend-architecture)
4. [Prerequisites & Building](#prerequisites--building)
5. [CLI Usage](#cli-usage)
   - [Database Creation (`makedb`)](#database-creation-makedb)
   - [Local Alignment Search (`search`)](#local-alignment-search-search)
6. [HTTP API & Web Server](#http-api--web-server)
7. [Web Frontend UI](#web-frontend-ui)
8. [Configuration (`config.json`)](#configuration-configjson)
9. [Robustness & Resource Limits](#robustness--resource-limits)
10. [Security Hardening](#security-hardening)
11. [Docker Deployment](#docker-deployment)
12. [Testing & Continuous Integration](#testing--continuous-integration)
13. [Known Limitations & Differences from NCBI BLAST+](#known-limitations--differences-from-ncbi-blast)
14. [Project Directory Layout](#project-directory-layout)
15. [License](#license)

---

## Key Features

- **Standard C++20 Architecture**: Memory safety with RAII, `std::span`, `std::string_view`, zero heap allocations per seed hit, and `std::jthread` / thread-pool parallelism.
- **Three Interchangeable Search Backends**:
  - `local_engine`: Native clean-room C++20 BLAST engine with CSR k-mer indexing and banded Gotoh alignment.
  - `blastplus`: Subprocess runner for local NCBI BLAST+ (`blastn`) with JSON parsing and schema normalization.
  - `ncbi_remote`: Production-grade NCBI Common URL API client with persistent queue recovery, exponential backoff, and polite rate limiting.
- **Large Database & Multi-Volume Support (`.nal`)**:
  - Partitioning arbitrarily large databases into volumes (e.g. 200 MB chunks) via `.nal` alias files.
  - Concurrent or sequential volume searching with deterministic hit ordering and unified Karlin-Altschul effective search space statistics ($N_{\text{total}} = \sum N_v$).
  - Zero-copy memory-mapped (`mmap`) index loading for instant server boot times.
- **Symmetric DUST Masking**: Morgulis et al. (2006) algorithm for low-complexity query filtering (64-bp sliding windows, threshold 20).
- **Ungapped X-Drop Extension**: Configurable single-hit and two-hit rules with diagonal grouping and redundant seed suppression.
- **Banded Affine Gapped Alignment**: Gotoh ($H, E, F$) dynamic programming restricted to a half-band $W$ (default 32) and subwindow flank around the HSP diagonal. The final wide-window re-extension uses an adaptive band whose centre follows the alignment (at most one diagonal per row), so long alignments whose indels shift the diagonal by more than $W$ are recovered whole; HSPs already on the path of a re-extended alignment are not re-extended again, which keeps run time linear in query length.
- **Karlin-Altschul Statistics**: Rigorous bit score calculation, iterative database length adjustment ($m', n'$), and exact E-value evaluation.
- **Standard Output Formats**: Tabular TSV (`outfmt 6`), pairwise text report (`outfmt 0`), and structured JSON.
- **Embedded Web Server & GUI**: Dynamic backend selection, fixed-size thread pool, UUID job queue, real-time stage progress polling, interactive SVG hit distribution map, and sortable results table.

---

## Architecture & Pipeline

```
  [ FASTA Query ]
         |
  [ DUST Masking ] ---------> (Masks low-complexity regions to N)
         |
  [ Multi-Strand ] ---------> (Plus / Minus reverse-complement)
         |
  [ K-mer Rolling Seeding ] -> (Extracts k-mers, looks up WordIndex)
         |
  [ Diagonal Grouping ] ----> (Flat vector sort by (subj_idx, diagonal, q_pos))
         |
  [ Ungapped X-Drop ] ------> (Bidirectional extension with score cutoff)
         |
  [ Gap Trigger ] ----------> (Only ungapped HSPs >= 27 bits are gapped-extended)
         |
  [ Candidate Filtering ] --> (Deduplication, containment pruning, score threshold)
         |
  [ Banded Gapped DP ] -----> (Gotoh affine dynamic programming, half-band W=32)
         |
  [ Karlin-Altschul ] ------> (Bit score & E-value with finite-size corrections)
         |
  [ Formatted Output ] -----> (outfmt 6 TSV, outfmt 0 Text, or JSON)
```

---

## Search Backend Architecture

The search engine implements a polymorphic backend pattern through `SearchBackend`:

```
                    +--------------------+
                    |   SearchBackend    |
                    +--------------------+
                              |
       +----------------------+----------------------+
       |                      |                      |
+--------------+      +---------------+      +-----------------+
| local_engine |      |   blastplus   |      |   ncbi_remote   |
| (Native C++) |      | (Local BLAST+)|      |  (NCBI API)     |
+--------------+      +---------------+      +-----------------+
```

- **`local_engine`**: Native clean-room implementation requiring zero external binaries.
- **`blastplus`**: Runs local NCBI `blastn` with `-outfmt 15` (JSON), normalizing results into the unified schema.
- **`ncbi_remote`**: Submits queries to NCBI servers via HTTPS `CMD=Put` and polls `CMD=Get` with `FORMAT_TYPE=JSON2`. Features state persistence to disk across server reboots.

---

## Prerequisites & Building

### Dependencies
- C++20 compliant compiler (GCC 13+, Clang 16+)
- CMake 3.20+
- OpenSSL (libssl-dev)
- zlib (zlib1g-dev), used to read NCBI JSON2 results, which arrive as ZIP archives
- pthread

### Build Instructions

```bash
# Clone the repository
git clone https://github.com/username/blastcpp.git
cd blastcpp

# Release Build (Optimized -O3)
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel $(nproc)

# AddressSanitizer & UndefinedBehaviorSanitizer Build
cmake -B build-asan -S . -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer"
cmake --build build-asan --parallel $(nproc)

# ThreadSanitizer Build
cmake -B build-tsan -S . -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_FLAGS="-fsanitize=thread -fno-omit-frame-pointer"
cmake --build build-tsan --parallel $(nproc)
```

---

## CLI Usage

### Database Creation (`makedb`)
Creates a CSR k-mer indexed binary database (`.bidx`) or multi-volume database (`.nal`):

```bash
# Build single index for small/medium FASTA
./build/blastcpp makedb --in data/ecoli_mg1655.fasta --out data/ecoli_mg1655 --word-size 11

# Build multi-volume database partitioned by size (e.g. 200 MB per volume)
./build/blastcpp makedb --in data/large_dataset.fasta --out data/large_db --word-size 11 --max-vol-size 200000000
```

### Local Alignment Search (`search`)

```bash
# Standard tabular TSV format (outfmt 6)
./build/blastcpp search \
  --db data/ecoli_mg1655 \
  --query data/sample_ecoli.fasta \
  --outfmt 6 \
  --evalue 1e-5

# Pairwise alignment report (outfmt 0)
./build/blastcpp search \
  --db data/ecoli_mg1655 \
  --query data/sample_ecoli.fasta \
  --outfmt 0 \
  --dust true \
  --x-drop 20 \
  --band-width 32 \
  --out results.txt

# Structured JSON output
./build/blastcpp search \
  --db data/sample_ecoli \
  --query data/sample_ecoli.fasta \
  --outfmt json \
  --out results.json
```

#### Search Options Summary
| Flag | Description | Default |
| :--- | :--- | :--- |
| `--db <path>` | Path to database prefix (`.bidx` or `.nal`) | *Required* |
| `--query <path>` | Path to query FASTA file | *Required* |
| `--out <path>` | Output file | `stdout` |
| `--outfmt <fmt>` | Output format: `6` (TSV), `0` (Pairwise), `json` | `6` |
| `--evalue <val>` | Expectation value (E-value) cutoff threshold | `10.0` |
| `--strand <opt>` | Search strand: `both`, `plus`, `minus` | `both` |
| `--word-size <k>` | Seed word size ($7 \le k \le 13$, at least the database's $k$; `--fast` / `--task megablast` selects 28) | Database's $k$ |
| `--dust <bool>` | Enable/disable DUST low-complexity masking | `true` |
| `--x-drop`, `--xdrop <int>` | Ungapped extension X-dropoff parameter | `20` |
| `--band-width`, `--bandwidth <int>` | Gapped alignment band half-width ($W$) | `32` |
| `--max-target-seqs <N>` | Maximum number of subject sequences to keep | `100` |
| `--threads <N>` | Number of worker threads for parallel volume search | Hardware concurrency |
| `--gap-trigger <bits>` | Minimum ungapped bit score for an HSP to be gapped-extended (`0` disables) | `27` |

Search parameters are defined once for the CLI and the REST API (`include/blastcpp/search_params_schema.hpp`); `blastcpp search --help` lists all of them. Values are parsed strictly: `--xdrop 12abc` or `--max-target-seqs -1` are rejected with an error. A word size below the database's $k$ is rejected instead of being raised to $k$ silently.

---

## HTTP API & Web Server

`blastcpp_server` loads indexed databases (via memory-mapping or memory store) and exposes an asynchronous REST API:

```bash
# Start server with default configuration
./build/blastcpp_server --data-dir data --port 8080 --host 0.0.0.0 --web-dir web
```

### REST Endpoints
- `GET /api/backends`: Enumerates registered backends (`local_engine`, `blastplus`, `ncbi_remote`), availability, and loaded databases.
- `GET /api/databases`: Lists loaded databases for the specified backend (default: `local_engine`). Includes disk size and volume counts.
- `POST /api/blast`: Submits an alignment job. JSON body: `{"query": "...", "db": "...", "backend": "local_engine", ...}`. Returns `{"job_id": "<uuid>"}`. The optional `"gap_trigger"` field (bits, `0`–`1000`) sets the gap trigger for `local_engine`. Request bodies are limited to 5 MB (HTTP 413). A parameter with the wrong JSON type or an out-of-range value is answered with HTTP 400 naming the field (e.g. `Geçersiz parametre türü: word_size (tam sayı bekleniyor)`); FASTA queries containing non-nucleotide characters are rejected.
- `GET /api/jobs/{id}`: Polls execution status (`queued`, `running`, `done`, `error`), percentage progress, stage description, and RTOE wait estimates.
- `POST /api/jobs/{id}/cancel`: Cancels a queued or running job on any backend (see [Cancellation](#cancellation)). Answers 200 when the job was cancelled, 409 with the job's status when it had already finished (it is left unchanged), and 404 for unknown jobs.
- `GET /api/jobs/{id}/result?format=json|tsv|txt`: Retrieves completed search results in JSON, TSV, or pairwise text format. Errors: 404 unknown job, 400 job not finished yet, 500 job failed or was cancelled.
- Static Web Assets: Serves `index.html`, `results.html`, `style.css`, and `app.js` at root `/`.

---

## Web Frontend UI

The web interface is pure HTML5/CSS3/Vanilla JavaScript with **zero external CDN dependencies**, 100% offline capability, and complete Turkish localization:

1. **Search Portal (`index.html`)**:
   - FASTA sequence editor with automatic sequence length counter and format validation.
   - Client-side FASTA file upload.
   - Dynamic database selection with sequence counts and multi-volume disk indicators.
   - One-click **"Örnek Sorgu"** to load test queries.
   - Collapsible **Gelişmiş Ayarlar** (word size, E-value threshold, match/mismatch scores, gap penalties, X-drop, strand selection, DUST filter).

2. **Results View (`results.html`)**:
   - Real-time animated progress bar with stage description and RTOE warning indicators.
   - **Sorgu Özeti**: Metadata, query length, database information, and total hits.
   - **Grafiksel Özet (SVG Alignment Map)**: Dynamic visual distribution ruler with bit-score color-coded alignment tracks ($\ge 200$, $80\text{--}200$, $50\text{--}80$, $40\text{--}50$, $<40$), hover tooltips, and click-to-scroll navigation.
   - **Sonuç Tablosu**: Multi-column sortable table (Subject, Description, Max Score, Total Score, Query Coverage %, E-value, % Identity).
   - **Hizalamalar**: Monospace 60-column pairwise alignments with coordinates, midline match bars, highlighted mismatches, and visual gap markers.
   - **Direct Export**: One-click downloads in TSV (`outfmt 6`), JSON, or Text (`outfmt 0`).

---

## Configuration (`config.json`)

`blastcpp_server` reads configuration from `config.json` (or the file passed via `--config`):

```json
{
  "blastn_path": "/usr/bin/blastn",
  "blastdb_dir": "data",
  "enabled_backends": [
    "local_engine",
    "blastplus",
    "ncbi_remote"
  ],
  "limits": {
    "max_query_length": 100000,
    "max_concurrent_jobs": 4,
    "timeout_seconds": 600,
    "max_blastn_processes": 2
  },
  "ncbi": {
    "email": "user@example.com",
    "tool": "blastcpp",
    "base_url": "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
    "min_request_interval_seconds": 10.0,
    "min_poll_interval_seconds": 60.0,
    "max_concurrent_jobs": 2,
    "max_daily_requests": 100,
    "counter_file": "data/ncbi_counter.json",
    "jobs_file": "data/ncbi_jobs.json"
  }
}
```

### Configuration Field Reference
| Field | Type | Description | Default |
| :--- | :--- | :--- | :--- |
| `blastn_path` | string | Filesystem path to the local NCBI `blastn` executable | `"blastn"` |
| `blastdb_dir` | string | Directory containing NCBI BLAST formatted database files | `"data"` |
| `enabled_backends` | array | List of active backends (`local_engine`, `blastplus`, `ncbi_remote`) | All 3 enabled |
| `limits.max_query_length` | integer | Maximum permissible query sequence length in nucleotides | `100000` |
| `limits.max_concurrent_jobs` | integer | Maximum concurrent jobs in the local worker thread pool | `4` |
| `limits.timeout_seconds` | integer | Execution timeout for external subprocesses and searches | `600` |
| `limits.max_blastn_processes` | integer | Concurrency cap for external `blastn` subprocesses (at most 16) | `2` |
| `limits.job_retention_seconds` | integer | How long finished jobs and their results stay available | `3600` |
| `limits.max_stored_jobs` | integer | Maximum number of finished jobs kept per backend (oldest removed first) | `1000` |
| `ncbi.email` | string | Mandatory contact email required by NCBI Usage Guidelines | *Empty* |
| `ncbi.tool` | string | Tool identifier string submitted in NCBI requests | `"blastcpp"` |
| `ncbi.base_url` | string | NCBI Common URL API endpoint | `https://blast.ncbi.nlm.nih.gov/Blast.cgi` |
| `ncbi.min_request_interval_seconds` | float | Minimum wait time between consecutive NCBI submissions | `10.0` |
| `ncbi.min_poll_interval_seconds` | float | Minimum interval between RID status poll requests | `60.0` |
| `ncbi.max_concurrent_jobs` | integer | Concurrency cap for in-flight NCBI requests | `2` |
| `ncbi.max_daily_requests` | integer | Maximum permitted NCBI requests within a 24-hour window | `100` |
| `ncbi.counter_file` | string | File path for persisting daily request quota usage | `"data/ncbi_counter.json"` |
| `ncbi.jobs_file` | string | File path for persisting active RID status across restarts | `"data/ncbi_jobs.json"` |
| `server.trusted_proxies` | array | Reverse-proxy addresses whose `X-Forwarded-For` header is used to identify clients for rate limiting. When empty, the header is ignored. | `[]` |

When the server runs behind a reverse proxy (e.g. nginx), add the proxy's address so that clients are rate-limited individually:

```json
{
  "server": {
    "trusted_proxies": ["127.0.0.1"]
  }
}
```

---

## Robustness & Resource Limits

### Index File Validation
Every `.bidx` loader (memory-mapped and stream) checks each header field and section against the file size before using it, and verifies the index structure: sequence start/length pairs lie inside the sequence data, the k-mer bucket count matches the word size, the CSR offset table starts at 0, never decreases and ends at the position count, and every k-mer position lies inside the sequence data. A corrupted or truncated file is rejected with `Corrupted database index file: ...` instead of crashing or returning wrong hits. `Database::load` and `WordIndex::load` leave the object unchanged when a load fails.

### Database Files
- `.bidx` and `.nal` files are written to a temporary file and renamed into place, so rewriting a database that a running server has memory-mapped does not invalidate its mapping, and a failed write (e.g. disk full) leaves the previous file intact.
- For multi-volume databases, the total length and sequence count used for statistics are summed from the loaded volumes; the alias file's `LENGTH` / `NSEQ` lines are not needed.

### Error Handling in Parallel Searches
An error raised while searching queries or volumes in parallel (for example a query longer than `max_query_length`) is passed back to the caller after all worker threads have stopped, instead of terminating the process. The CLI reports it and exits with status 1; the server marks only the affected job as failed.

### Cancellation
`POST /api/jobs/{id}/cancel` marks a queued or running job as `error` with stage `İptal edildi`, and the job keeps that state:
- `local_engine`: the running search observes a `std::stop_token` and stops early; its result is never published afterwards.
- `blastplus`: the running `blastn` process is killed together with its process group.
- `ncbi_remote`: no further requests are made for the job, and a response that arrives after the cancel is ignored.

Cancelling a job that has already finished does not change it (HTTP 409).

### Job Retention
Finished jobs (done, failed or cancelled) stay available for `limits.job_retention_seconds` after they finish, and at most `limits.max_stored_jobs` finished jobs are kept per backend (oldest removed first). Queued and running jobs are never removed, however long they run.

### NCBI Remote Backend
- Results requested with `FORMAT_TYPE=JSON2` arrive as a ZIP archive of JSON files; they are extracted (with size and CRC checks) and read in query order. Plain JSON responses are accepted as well.
- Status polls and result downloads that fail with HTTP 408, 429 or 5xx, or return a page without a status line, are retried with exponential backoff (up to 5 times) instead of failing the job.
- Jobs restored after a server restart keep their query names and lengths.

### Memory Bounds
| Limit (`SearchParams`) | Purpose | Default |
| :--- | :--- | :--- |
| `max_dp_cells` | Band cells per gapped alignment window (one traceback byte each). Wider windows are narrowed around the seed; a seed longer than the budget is reported as its gapless alignment. `0` = unlimited. | `64,000,000` |
| `max_seed_hits` | Seed hits held in memory at once (16 bytes each). Larger hit sets are processed in batches of whole subjects with identical results. If a single subject exceeds the limit, the search fails with an error suggesting DUST masking or `makedb --max-occ`. `0` = unlimited. | `16,000,000` |

### Gap Trigger
As in NCBI BLAST+ blastn, only ungapped HSPs scoring at least 27 bits are passed to gapped extension. The bit score is converted to a raw score with the ungapped Karlin-Altschul parameters (`(bits · ln 2 + ln K) / λ`); for +2/−3 these are the values BLAST+ reports and uses (λ = 0.634, K = 0.408), so 27 bits is a raw score of 28, as in BLAST+. The threshold is set with `--gap-trigger` (CLI), `"gap_trigger"` (REST API) or `SearchParams::gap_trigger_bits`; `0` disables it. Ungapped HSPs below the threshold are not gapped-extended but, as in BLAST+, are still reported as ungapped alignments when they pass the E-value threshold; HSPs lying inside a gapped alignment are skipped. This keeps weak chance matches (11–13 bp) from each being gapped-extended without changing which hits are reported.

### Output Details
- Minus-strand alignments from `local_engine` use the same orientation as NCBI BLAST+: the query row reads along the plus-strand query and the subject row is the reverse complement of the subject, matching the coordinates shown in pairwise output.
- E-value thresholds are passed to `blastn` (`-evalue`) and NCBI (`EXPECT`) in full precision (e.g. `1e-10`) rather than rounded to six decimals.
- Results fetched from multi-volume databases report the total sequence count and length of all volumes.

---

## Security Hardening

`blastcpp` adheres to strict web and systems security best practices:

- **Strict Content Security Policy (CSP)**:
  `default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:;`
  Zero `'unsafe-inline'` or `'unsafe-eval'` directives. All styles are defined in external stylesheets.
- **XSS-Safe DOM Manipulation**:
  Zero `innerHTML` or `document.write` usage across the frontend codebase (`web/app.js`). All dynamic elements and user-supplied metadata are rendered safely using `document.createElement`, `textContent`, and `replaceChildren`.
- **Path-Free Turkish Error Sanitization**:
  All 13 system and backend error modes return fixed, clear Turkish messages. User-provided values (`db_name`, `backend_name`, `job_id`), stack traces, and internal server paths (`/root/`, `/home/`, `/tmp/`) are strictly prevented from reflecting in responses.
- **Sliding-Window IP Rate Limiting**:
  Protects API endpoints against denial-of-service, returning HTTP 429 with `Retry-After` headers. Clients are identified by their connection address; `X-Forwarded-For` is only honoured from addresses listed in `server.trusted_proxies`, and then the right-most untrusted entry is used, so a client cannot choose its own identity. Clients whose request window has expired are dropped from memory.
- **Bounded Request Bodies**:
  Request bodies are limited to 5 MB. Requests with a larger `Content-Length` are rejected without buffering the body, and chunked bodies are read incrementally and cut off at the limit.
- **Path Traversal Protection**:
  Strict regex validation (`^[A-Za-z0-9_.-]+$`) and `..` rejection on all database names and job identifiers.
- **Unpredictable Job Identifiers**:
  Job identifiers grant access to results, so every identifier is a version 4 UUID whose random bits come from the operating system's random source.
- **Private Temporary Files**:
  The query file handed to `blastn` is created exclusively with owner-only permissions (`0600`) and without following symbolic links.
- **Safe Subprocess Invocation**:
  Starts `blastn` with `posix_spawnp` and a prepared argument vector, without invoking a shell, which eliminates command injection. No code runs in the child between fork and exec, output pipes are close-on-exec, the process group is set at spawn time, and (with glibc 2.34+) all descriptors above stderr are closed in the child so `blastn` does not inherit the server's sockets.

---

## Docker Deployment

### Multi-Stage Container Build
The included `Dockerfile` utilizes a minimal multi-stage build running under an unprivileged user (`blastcpp:blastcpp`, UID/GID 1001):

```bash
# Build standalone container
docker build -t blastcpp:latest .

# Run container mounting local data and log directories
docker run -d \
  -p 8080:8080 \
  -v $(pwd)/data:/blastcpp/data:ro \
  -v $(pwd)/logs:/blastcpp/logs \
  --name blastcpp_server \
  blastcpp:latest
```

### Docker Compose
```bash
# Start container with volume mounts
docker compose up -d

# Check health and status
docker compose ps

# Shutdown
docker compose down
```

---

## Testing & Continuous Integration

`blastcpp` includes an exhaustive Catch2 test suite (171 test cases, 37,290 assertions) verified across three compilation profiles. One test runs a real `blastn` search and is skipped when NCBI BLAST+ and its test database are not installed:

```bash
# Run test suite via CTest
ctest --test-dir build --output-on-failure

# Run end-to-end web server smoke test
bash scripts/smoke_test_web.sh

# Run 3-run matrix across Normal, ASan+UBSan, and TSan
python3 scripts/verify_sanitizer_matrix.py
```

### Verification Matrix Summary
| Build Profile | Compiler Flags | Test Cases | Total Assertions | Sanitizer Status |
| :--- | :--- | :--- | :--- | :--- |
| **Normal (Release)** | `-O3 -DNDEBUG` | 171 / 171 Passed | 37,290 | Clean |
| **ASan + UBSan** | `-fsanitize=address,undefined -g` | 171 / 171 Passed | 37,290 | 0 errors / 0 UB |
| **ThreadSanitizer** | `-fsanitize=thread -g` (`setarch x86_64 -R`) | 171 / 171 Passed | 37,290 | 0 data races |

### Validation against NCBI BLAST+

The [`validation/`](validation/README.md) folder compares blastcpp with `blastn` on the same scoring parameters: sensitivity against planted homologs (100–60 % identity), E-value calibration on random sequences, run time and peak memory, and an optional end-to-end check against the real NCBI service. One command produces a self-contained HTML report with charts and tables:

```bash
python3 validation/run_validation.py            # quick profile
python3 validation/run_validation.py --full     # thesis profile
```

---

## Known Limitations & Differences from NCBI BLAST+

1. **IUPAC Ambiguity Codes (R, Y, S, W, K, M, B, D, H, V)**:
   - `blastcpp` encodes nucleotide sequences strictly in 2 bits (A=0, C=1, G=2, T=3). Non-ACGT characters are treated as non-matching bases. NCBI BLAST+ supports IUPAC ambiguity codes via partial score matrices.
2. **Off-Diagonal Tandem Repeat Pruning**:
   - `blastcpp` candidate HSP overlap filtering prunes an HSP if both its query and subject intervals fall entirely within the bounding rectangle of a higher-scoring HSP. NCBI BLAST+ retains secondary HSPs situated on different diagonals in tandem repeat regions.
3. **Execution Runtime on Large Databases**:
   - On ~600 Mb databases (`ref_viruses_rep_genomes`), `blastcpp` is ~15x slower than NCBI BLAST+ due to single-k-mer seeding versus NCBI's SIMD/AVX2-accelerated 16-base packed scanning and preliminary score cutoffs. This clean-room design favors clarity and academic correctness over hardware-specific vectorization.

---

## Project Directory Layout

```
blastcpp/
├── CMakeLists.txt                # Build configuration (C++20, warnings, dependencies)
├── Dockerfile                    # Multi-stage Docker build (gcc-builder -> debian-slim, non-root)
├── docker-compose.yml            # Container orchestration with volume mounts
├── config.example.json           # Template server configuration file
├── SECURITY_CHECKLIST.md         # Comprehensive security and hardening audit checklist
├── REPORT_PERFORMANCE.md         # Large-database benchmarking and profiling report
├── VERIFICATION_12c.md           # v1.0 verification evidence and test logs
├── include/blastcpp/             # Public C++20 header files
│   ├── backend.hpp               # SearchBackend interface, job errors, AppConfig, BackendRegistry
│   ├── backend_local.hpp         # LocalEngineBackend (clean-room engine)
│   ├── backend_blastplus.hpp     # BlastPlusBackend (local NCBI blastn)
│   ├── backend_ncbi.hpp          # NcbiRemoteBackend (NCBI Common URL API client)
│   ├── blast_json.hpp            # Shared parser for BLAST JSON HSPs (outfmt 15 / JSON2)
│   ├── database_registry.hpp     # Registry of loaded databases
│   ├── dust.hpp                  # DUST low-complexity score & masking
│   ├── encoding.hpp              # 2-bit/1-byte nucleotide encoding & packing
│   ├── extend.hpp                # Ungapped X-drop extension
│   ├── fasta.hpp                 # Streaming FASTA parser & writer
│   ├── fileutil.hpp              # Atomic file replacement
│   ├── gapped.hpp                # Banded Gotoh affine gapped alignment
│   ├── index.hpp                 # Database sequence store, CSR WordIndex, .nal & mmap
│   ├── job_manager.hpp           # Local jobs, thread pool
│   ├── job_store.hpp             # Retention policy for finished jobs
│   ├── output.hpp                # outfmt 6 TSV, outfmt 0 pairwise, JSON formatters
│   ├── search.hpp                # Multi-threaded search pipeline & volume merging
│   ├── search_params_schema.hpp  # Search parameters shared by the CLI and the REST API
│   ├── server.hpp                # HTTP server setup and REST routing
│   ├── stats.hpp                 # Karlin-Altschul parameters, bit scores, E-values
│   ├── subprocess.hpp            # Running blastn (posix_spawnp, timeouts, cancellation)
│   ├── types.hpp                 # Core structs, constants, and enums
│   └── ziparchive.hpp            # In-memory ZIP reader for NCBI results
├── src/                          # C++ implementation source files
│   ├── main.cpp                  # CLI executable entry point (makedb / search)
│   ├── server_main.cpp           # HTTP server CLI entry point (blastcpp_server)
│   ├── server_routes.cpp         # REST endpoint handlers
│   └── ...                       # Implementation units (.cpp)
├── web/                          # Static zero-dependency web frontend (Turkish UI)
│   ├── index.html                # Search portal & parameter controls
│   ├── results.html              # NCBI-style visual results page
│   ├── style.css                 # Hardened stylesheet (zero inline CSS)
│   └── app.js                    # Safe DOM rendering (zero innerHTML)
├── scripts/                      # Automation & evaluation scripts
│   ├── smoke_test_web.sh         # End-to-end web server smoke test
│   ├── verify_sanitizer_matrix.py# 3-run Normal/ASan/TSan assertion verifier
│   └── ...
└── tests/                        # Catch2 unit and integration test suite (171 tests)
```

---

## License

This project is developed as an undergraduate graduation thesis demonstrating clean-room algorithmic implementations of biological sequence alignment. Distributed under the MIT License.
