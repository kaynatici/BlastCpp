# blastcpp

An educational, clean-room implementation of a BLAST-like local nucleotide search algorithm (`blastn`-style) written from scratch in modern C++20.

## Key Features & Design Principles
- **Modern C++20**: Utilizing `std::span`, `std::string_view`, standard concepts, and RAII.
- **Self-Contained**: Implemented without external alignment libraries or BLAST+ bindings.
- **Strict Quality**: Builds cleanly with `g++` and `clang++` under `-Wall -Wextra -Wpedantic -Werror`.
- **Catch2 v3**: Unit testing framework integrated seamlessly via CMake `FetchContent`.
- **Reproducible**: Automated cross-compiler build and test verification via `scripts/check.sh`.

## Project Structure
```text
blastcpp/
  CMakeLists.txt           # Build configuration
  NOTES.md                 # Architectural log and graduation thesis documentation
  README.md                # Project documentation
  include/blastcpp/        # Public headers
    types.hpp              # Fundamental data structures (SeqRecord, Hsp, Strand)
    encoding.hpp           # 1-byte nucleotide encoding (A=0, C=1, G=2, T=3, N=4)
    fasta.hpp              # FASTA reader and parser
    index.hpp              # K-mer table indexer
    seed.hpp               # Seed matching engine
    extend.hpp             # Ungapped extension with X-dropoff
    gapped.hpp             # Banded dynamic programming gapped extension
    stats.hpp              # Karlin-Altschul statistics (Bit score, E-value)
    search.hpp             # Search pipeline orchestrator
    output.hpp             # Result formatters (pairwise, tabular, JSON)
  src/                     # Library implementations and CLI entry point
  tests/                   # Catch2 unit tests
  scripts/                 # Automation scripts (e.g. check.sh)
  web/                     # Frontend UI assets (planned milestone)
  data/                    # Sample sequence databases and test FASTA files
```

## Quick Start

### Prerequisites
- C++20 compatible compiler: GCC 12+ or Clang 16+
- CMake 3.20 or newer
- Git

### Build and Run Tests
```bash
# Configure and build
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
cmake --build build -j$(nproc)

# Run unit tests (50 test cases)
ctest --test-dir build --output-on-failure

# Or run test binary directly
./build/blastcpp_tests
```

### Run Full Cross-Compiler CI Checks & ThreadSanitizer
```bash
# Automated GCC + Clang check
./scripts/check.sh

# Web frontend smoke test
./scripts/smoke_test_web.sh
```

## Usage

### 1. Build Database Index (`makedb`)
```bash
./build/blastcpp makedb --in data/sample_ecoli.fasta --out data/ecoli --word-size 11
```

### 2. Search from Command Line (`search`)
```bash
# Tabular BLAST format (outfmt 6)
./build/blastcpp search --db data/ecoli --query query.fasta --outfmt 6

# Pairwise alignment report (outfmt 0)
./build/blastcpp search --db data/ecoli --query query.fasta --outfmt 0

# JSON export for pipelines
./build/blastcpp search --db data/ecoli --query query.fasta --outfmt json --out results.json
```

### 3. Start Web UI & REST Job Server (`blastcpp_server`)
```bash
./build/blastcpp_server --data-dir data --web-dir web --port 8080
```
Open your web browser at **`http://localhost:8080/`**.

## Manual Web Testing Steps
1. **Prepare Database**:
   ```bash
   ./build/blastcpp makedb --in data/sample_ecoli.fasta --out data/sample_ecoli --word-size 11
   ```
2. **Start Server**:
   ```bash
   ./build/blastcpp_server --data-dir data --web-dir web --port 8080
   ```
3. **Open Browser**: Navigate to `http://localhost:8080/`.
4. **Test Query Input**:
   - Click **"Örnek Sorgu"** to auto-fill a valid test sequence.
   - Or paste a FASTA formatted sequence into the textarea.
   - Or click **"FASTA Dosyası Yükle"** to load a local `.fasta` file.
5. **Adjust Parameters**:
   - Expand **"Gelişmiş Arama Ayarları"** to configure Word Size ($k$), E-value cutoff, Strand (`both`, `plus`, `minus`), or DUST filtering.
6. **Execute Search**:
   - Click **"BLAST Arama Yap"**.
   - Observe real-time progress bar and stage updates on `results.html`.
   - Inspect the **Sorgu Özeti**, interactive **Grafiksel Özet (SVG)**, sortable **Sonuç Tablosu**, and monospace **Hizalama Detayları**.
7. **Download Outputs**:
   - Click **"TSV İndir"**, **"JSON İndir"**, or **"Metin (TXT) İndir"** to verify file exports.

