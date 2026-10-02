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
cmake --build build

# Run unit tests
ctest --test-dir build --output-on-failure

# Or run tests directly
./build/blastcpp_tests
```

### Run CI Check Script
```bash
./scripts/check.sh
```
