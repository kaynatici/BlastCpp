# blastcpp: Modern C++20 Clean-Room BLAST Implementation

[![C++20](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://en.cppreference.com/w/cpp/20)
[![CMake](https://img.shields.io/badge/CMake-3.20%2B-brightgreen.svg)](https://cmake.org/)
[![Docker](https://img.shields.io/badge/Docker-Ready-blue.svg)](https://www.docker.com/)
[![Tests](https://img.shields.io/badge/Tests-59%2F59%20Passed-success.svg)](#testing--continuous-integration)

**`blastcpp`** is an educational, clean-room local nucleotide sequence alignment engine (blastn-style) written in modern C++20 for an undergraduate graduation thesis. It implements the complete seed-and-extend local alignment pipeline—direct-addressing CSR k-mer indexing, configurable single-hit (default) and two-hit ungapped extension with X-dropoff, Gotoh banded affine gapped dynamic programming, and Karlin-Altschul statistical significance modeling—without wrapping or depending on NCBI BLAST+.

In addition to the core search library and CLI tools, `blastcpp` provides a multi-backend search abstraction supporting both the clean-room engine (`local_engine`) and local NCBI BLAST+ (`blastplus`), an asynchronous REST API job server, and a pure static, zero-dependency offline web frontend styled after the NCBI BLAST web interface with full Turkish localization.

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
8. [Docker Deployment](#docker-deployment)
9. [Testing & Continuous Integration](#testing--continuous-integration)
10. [Project Directory Layout](#project-directory-layout)
11. [License](#license)

---

## Key Features

- **Standard C++20 Architecture**: Memory safety with RAII, `std::span`, `std::string_view`, zero heap allocations per seed hit, and `std::jthread` parallelism.
- **Interchangeable Search Backends**: Unified `SearchBackend` interface supporting the native clean-room engine (`local_engine`) and local NCBI BLAST+ binary (`blastplus`) with identical output schemas.
- **CSR K-mer Indexing**: Compressed Sparse Row (counting sort) direct lookup table ($4^k + 1$ entries) supporting word sizes $7 \le k \le 16$ with $O(1)$ lookup time.
- **Symmetric DUST Masking**: Morgulis et al. (2006) algorithm for low-complexity query filtering (64-bp sliding windows, threshold 20).
- **Ungapped X-Drop Extension**: Configurable single-hit and two-hit rules with diagonal grouping and redundant seed suppression.
- **Banded Affine Gapped Alignment**: Gotoh ($H, E, F$) dynamic programming restricted to a half-band $W$ (default 32) and subwindow flank around the HSP diagonal.
- **Karlin-Altschul Statistics**: Rigorous bit score calculation, iterative database length adjustment ($m', n'$), and exact E-value evaluation.
- **Standard Output Formats**: Tabular TSV (`outfmt 6`), pairwise text report (`outfmt 0`), and structured JSON.
- **Multi-Strand Support**: Evaluates Plus, Minus (reverse complement), or Both strands with BLAST-standard coordinate formatting ($s_{\text{start}} > s_{\text{end}}$ for minus hits).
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
  [ Banded Gotoh DP ] ------> (Affine gap local alignment within band W=32)
         |
  [ Overlap Removal ] ------> (Deduplicates redundant / nested HSPs)
         |
  [ Karlin-Altschul ] ------> (Computes bit scores and E-values)
         |
  [ Output Formats ] -------> (outfmt 6 TSV / outfmt 0 Text / JSON)
```

---

## Search Backend Architecture

`blastcpp` implements a polymorphic backend abstraction (`SearchBackend`) managed by a thread-safe `BackendRegistry`:

```
                    +---------------------------+
                    |   SearchBackend (Base)    |
                    +-------------+-------------+
                                  |
            +---------------------+---------------------+
            |                                           |
            v                                           v
+-----------------------+                   +-----------------------+
|  LocalEngineBackend   |                   |   BlastPlusBackend    |
+-----------------------+                   +-----------------------+
| - Clean-room C++20    |                   | - Local `blastn` CLI  |
| - In-memory CSR index |                   | - Secure subprocess   |
| - Custom Gotoh DP     |                   | - `-outfmt 15` parser |
| - Native stats        |                   | - Temp file RAII      |
+-----------------------+                   +-----------------------+
```

### Supported Backends:
1. **`local_engine`** (Default): In-memory C++20 clean-room alignment engine.
2. **`blastplus`**: Subprocess runner interfacing with local NCBI BLAST+ (`blastn`). Enabled automatically when `blastn` is detected in system path.

### Downloading NCBI BLAST Databases:
A helper script is provided to download curated NCBI nucleotide databases:
```bash
# List available databases and disk requirements
python3 scripts/fetch_ncbi_blastdb.py --list

# Download and decompress viral representative genomes
python3 scripts/fetch_ncbi_blastdb.py --db ref_viruses_rep_genomes --outdir data
```


---

## Prerequisites & Building

### Dependencies
- C++20 compliant compiler: **GCC 13+** or **Clang 18+**
- **CMake 3.20+**
- **Ninja** or **Make**
- Python 3.10+ (for validation/benchmark scripts)

### Build Commands
```bash
# Clone the repository
git clone https://github.com/your-username/blastcpp.git
cd blastcpp

# Build with CMake in Release mode (-O3)
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j$(nproc)

# Alternatively, using the Makefile
make build
```

---

## CLI Usage

### Database Creation (`makedb`)
Builds a binary indexed database (`.bidx`) from a FASTA file:
```bash
# Build index with word size k=11
./build/blastcpp makedb --in data/ecoli_mg1655.fasta --out data/ecoli_mg1655 --word-size 11

# Build index with optional max-occurrence cap (drops frequent k-mers)
./build/blastcpp makedb --in data/viruses.fasta --out data/viruses --word-size 11 --max-occ 500
```

### Local Alignment Search (`search`)
Performs sequence alignment searches against indexed databases:

```bash
# Tabular BLAST output (outfmt 6 TSV)
./build/blastcpp search \
  --db data/lambda_phage \
  --query data/sample_query.fasta \
  --outfmt 6 \
  --evalue 1e-5 \
  --strand both \
  --out results.tsv

# Pairwise alignment report (outfmt 0 text)
./build/blastcpp search \
  --db data/ecoli_mg1655 \
  --query data/sample_ecoli.fasta \
  --outfmt 0 \
  --dust true \
  --x-drop 20 \
  --band-width 32 \
  --out results.txt

# Structured JSON format (for web/API pipelines)
./build/blastcpp search \
  --db data/lambda_phage \
  --query data/sample_query.fasta \
  --outfmt json \
  --out results.json
```

#### Search Options Summary
| Flag | Description | Default |
| :--- | :--- | :--- |
| `--db <path>` | Path to database prefix (`.bidx` file) | *Required* |
| `--query <path>` | Path to query FASTA file | *Required* |
| `--out <path>` | Output destination (`-` for stdout) | `stdout` |
| `--outfmt <fmt>` | Output format: `6` (TSV), `0` (Pairwise), `json` | `6` |
| `--evalue <val>` | Expectation value (E-value) cutoff threshold | `10.0` |
| `--strand <opt>` | Search strand: `both`, `plus`, `minus` | `both` |
| `--word-size <k>` | K-mer seed length ($7 \le k \le 16$) | DB index $k$ |
| `--dust <bool>` | Enable/disable DUST low-complexity masking | `true` |
| `--x-drop <int>` | Ungapped extension X-dropoff parameter | `20` |
| `--band-width <int>` | Gapped alignment band half-width ($W$) | `32` |
| `--max-target-seqs <N>` | Maximum number of subject sequences to keep | `100` |

---

## HTTP API & Web Server

`blastcpp_server` loads indexed databases into memory once and exposes a high-throughput multi-threaded REST API:

```bash
# Start the server on port 8080
./build/blastcpp_server --data-dir data --port 8080 --host 0.0.0.0 --web-dir web
```

### REST Endpoints
- `GET /api/backends`: Enumerates all registered search engines (`local_engine`, `blastplus`, `ncbi_remote`), availability status, and their respective database catalogs.
- `GET /api/databases`: Lists loaded databases for the specified engine (defaults to `local_engine`).
- `POST /api/blast`: Submits an alignment search job (accepts JSON payload with query FASTA, database name, backend selector, and parameters). Returns `{"job_id": "<uuid>"}`. Input errors return HTTP 400/413/429 with sanitized Turkish error messages.
- `GET /api/jobs/{id}`: Polls execution progress (`queued`, `running`, `done`, `error`), stage, and estimated wait times (RTOE).
- `POST /api/jobs/{id}/cancel`: Immediately cancels an in-flight or queued search job across any backend.
- `GET /api/jobs/{id}/result?format=json|tsv|txt`: Retrieves finished results in JSON, TSV, or pairwise text format.
- Static Web Assets: Serves `index.html`, `results.html`, `style.css`, and `app.js` at root `/`.

---

## Web Frontend UI

The web interface is pure HTML5/CSS3/Vanilla JavaScript with **zero external CDN dependencies** and 100% offline capability:

1. **Search Portal (`index.html`)**:
   - FASTA textarea with real-time base pair counting and character validation.
   - Client-side file upload (`.fasta`, `.fa`, `.fna`, `.txt`).
   - Database dropdown populated from `/api/databases`.
   - One-click **"Örnek Sorgu"** button to load a sample query.
   - Collapsible **Gelişmiş Ayarlar** (word size, E-value threshold, match/mismatch, gap penalties, X-drop, strand selection, DUST filter).

2. **Results View (`results.html`)**:
   - Live progress indicator with stage description.
   - **Sorgu Özeti**: Query metadata, length, database information, and hit count.
   - **Grafiksel Özet (SVG Alignment Map)**: Dynamic visual distribution ruler with bit-score color-coded alignment tracks ($\ge 200$, $80\text{--}200$, $50\text{--}80$, $40\text{--}50$, $<40$), hover tooltips, and click-to-scroll navigation.
   - **Sonuç Tablosu**: Multi-column sortable table (Subject, Description, Max Score, Total Score, Query Coverage %, E-value, % Identity).
   - **Hizalamalar**: Monospace 60-column pairwise alignments with coordinates, midline match bars, highlighted mismatches, and visual gap markers.
   - **Direct Export**: Instant downloads in TSV (`outfmt 6`), JSON, or Text (`outfmt 0`).

---

## Docker Deployment

### Multi-Stage Dockerfile
Build and run the standalone container:
```bash
# Build Docker image
docker build -t blastcpp:latest .

# Run container mounting the local data directory
docker run -d -p 8080:8080 -v $(pwd)/data:/blastcpp/data:ro --name blastcpp_server blastcpp:latest
```

### Docker Compose
```bash
# Launch with docker compose
docker compose up -d

# Stop container
docker compose down
```
Access the application at `http://localhost:8080`.

---

## Testing & Continuous Integration

`blastcpp` includes an exhaustive Catch2 test suite (74 tests, 24,961 assertions) covering all pipeline stages:

```bash
# Run unit & integration tests
make test

# Run full multi-compiler and sanitizer CI check (GCC, Clang, ASan, UBSan)
make check

# Run end-to-end web server smoke test
make smoke

# Run NCBI BLAST+ concordance validation suite
make validate

# Run sensitivity & runtime benchmarks
make benchmark
```

---

## Project Directory Layout

```
blastcpp/
├── CMakeLists.txt                # Build configuration (C++20, warnings, dependencies)
├── Dockerfile                    # Multi-stage Docker build (gcc-builder -> debian-slim)
├── docker-compose.yml            # Container orchestration with volume mount
├── Makefile                      # Developer shortcut tasks
├── README.md                     # Comprehensive project documentation
├── NOTES.md                      # Design notes, parameter sources, benchmarks, and REPORT_NOTES
├── REPORT_VALIDATION.md          # Automated concordance report vs NCBI BLAST+
├── include/blastcpp/             # Public C++20 header files
│   ├── dust.hpp                  # DUST low-complexity score & masking
│   ├── encoding.hpp              # 2-bit/1-byte nucleotide encoding & packing
│   ├── extend.hpp                # Ungapped X-drop extension
│   ├── fasta.hpp                 # Streaming FASTA parser & writer
│   ├── gapped.hpp                # Banded Gotoh affine gapped alignment
│   ├── index.hpp                 # Database sequence store & CSR WordIndex
│   ├── output.hpp                # outfmt 6 TSV, outfmt 0 pairwise, JSON formatters
│   ├── search.hpp                # End-to-end search pipeline & multithreading
│   ├── seed.hpp                  # K-mer seeding & diagonal grouping
│   ├── server.hpp                # REST API, thread pool, and job queue
│   ├── stats.hpp                 # Karlin-Altschul parameters, bit scores, E-values
│   └── types.hpp                 # Core structs, constants, and enums
├── src/                          # C++ implementation source files
│   ├── main.cpp                  # CLI executable entry point (makedb / search)
│   ├── server_main.cpp           # HTTP server CLI entry point (blastcpp_server)
│   └── ...                       # Implementation units (.cpp)
├── web/                          # Static zero-dependency web frontend (Turkish UI)
│   ├── index.html                # Search portal & parameter controls
│   ├── results.html              # NCBI-style visual results page
│   ├── style.css                 # Clean modern stylesheet
│   └── app.js                    # Vanilla JS application logic & SVG renderer
├── scripts/                      # Automation & evaluation scripts
│   ├── check.sh                  # Multi-compiler sanitizer CI runner
│   ├── smoke_test_web.sh         # End-to-end web server smoke test
│   ├── download_sample_data.py   # NCBI RefSeq genome downloader (with rate limiting)
│   ├── make_synthetic_db.py      # Offline synthetic database generator
│   ├── validate_vs_blast.py      # NCBI blastn concordance validator
│   └── sensitivity_benchmark.py  # 800-replicate mutation sensitivity benchmark
└── tests/                        # Catch2 unit and integration test suite (51 tests)
```

---

## License

This project is developed as an undergraduate graduation thesis demonstrating clean-room algorithmic implementations of biological sequence alignment. Distributed under the MIT License.
