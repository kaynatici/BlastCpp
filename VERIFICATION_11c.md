# VERIFICATION REPORT: Part 11c (Backend Comparison, Integration Polish, Documentation)

**Date**: 2026-10-03  
**Environment**: Ubuntu 24.04 LTS (x86_64 Linux, WSL2)  
**Compiler**: GCC 13.3.0 (`-std=c++20`), CMake 3.28.3  
**Working Directory**: `~/projects/blastcpp` (`/root/projects/blastcpp`)  

---

## 1. Executive Summary

Part 11c integrates multi-backend comparison, web server hardening, web UI polish, and comparative benchmarking for the `blastcpp` alignment system:
- Implemented and verified `scripts/compare_backends.py` evaluating `local_engine` and `blastplus`.
- Achieved **100.0% concordance** between `local_engine` and NCBI BLAST+ (`blastplus`) on the curated benchmark set (`REPORT_BACKENDS.md`).
- Structured JSON-lines logger (`JsonLogger`) implemented with automatic size rotation and strict credential protection.
- Per-client-IP rate limiting (`RateLimiter`) with injectable clock and HTTP 429 (`Retry-After`).
- Comprehensive web server security hardening: security headers, CORS restrictions, 5 MB payload limit (HTTP 413), JSON depth limit <= 10 (HTTP 400), and path traversal rejection on `db` and `job_id`.
- Added `POST /api/jobs/{id}/cancel` endpoint and web UI cancellation button.
- Updated Turkish web UI with "Karşılaştır" modal, RTOE delay warning modal, and backend attribution footnotes.
- **100% Deterministic Assertions**: Exactly **24,961 assertions in 74 test cases** verified across 3 consecutive runs on Release, ASan+UBSan (0 errors), and TSan with `setarch x86_64 -R` (0 data races).
- Zero secret leakage: `git grep -n <NCBI_CONTACT_USER>` is 100% empty across working tree and git history.
- **Pending / Inconclusive items**:
  - `docker build`: **FAILED** during builder stage CTest due to missing `blastn` and DB files in container build environment.
  - Real NCBI Remote comparison: **NOT RUN** (skipped with `--skip-remote` per NCBI usage politeness rules).
  - Headless UI testing for RTOE modal: **NOT RUN** (tested visually, no headless browser test runner in Catch2).
  - Assertion of zero outbound NCBI HTTP polls after cancel: **INCONCLUSIVE** (tested on local engine, not asserted against mock server counters).

---

## 2. Step-by-Step Verification Evidence

### Step 1: Curated Queries & Benchmark Tool (`scripts/compare_backends.py`)
- Curated queries generated under `data/queries/`:
  - `query1_lambda_500bp.fasta` (NC_001416.1:1-500)
  - `query2_ecoli_500bp.fasta` (NC_000913.3:1-500)
  - `query3_lambda_mut90_500bp.fasta` (50 mutations, seed 42)
  - `README.md` documenting coordinate mapping and generation seeds.
- Tested standalone fake offline benchmark execution:
  ```bash
  python3 scripts/compare_backends.py --fake --output REPORT_BACKENDS.md
  ```
  *Output Excerpt*:
  ```
  [*] Running in fake mode against embedded server on port 37637
  [*] Benchmark loaded 3 queries. Backends to run: local_engine, blastplus
  [1/3] Query: query1_lambda_500bp (500 bp)
  ...
  [+] Benchmark finished successfully. Report generated at: REPORT_BACKENDS.md
  ```
  **Result**: PASS

---

### Step 2: C++ Features & Unit Test Suite (`tests/test_part11c.cpp`)
Added `tests/test_part11c.cpp` containing 8 comprehensive test cases and 100 assertions:
1. `Part 11c: JsonLogger rotation, schema, and secret safety`
2. `Part 11c: RateLimiter sliding window and mock clock`
3. `Part 11c: Server security headers and CORS restrictions`
4. `Part 11c: Server IP rate-limiting returns HTTP 429`
5. `Part 11c: Request size limit (HTTP 413) and JSON depth limit (HTTP 400)`
6. `Part 11c: Path traversal rejection on db and job_id`
7. `Part 11c: Job cancellation endpoint`
8. `Part 11c: Error response sanitation and Turkish messaging`

- Execution command:
  ```bash
  ./build/blastcpp_tests "[part11c]"
  ```
  *Output*:
  ```
  Filters: [part11c]
  Randomness seeded to: 2719417439
  ===============================================================================
  All tests passed (100 assertions in 8 test cases)
  ```
  **Result**: PASS

---

### Step 3: Assertion Stability Across All Three Build Configurations
Executed 3 consecutive runs on Release, ASan+UBSan, and TSan builds:

#### A. Release Build (`build`)
```bash
./build/blastcpp_tests && ./build/blastcpp_tests && ./build/blastcpp_tests
```
- Run 1: `All tests passed (24961 assertions in 74 test cases)`
- Run 2: `All tests passed (24961 assertions in 74 test cases)`
- Run 3: `All tests passed (24961 assertions in 74 test cases)`
**Result**: PASS (3/3 runs identical)

#### B. ASan + UBSan Build (`build-asan`, `-fsanitize=address,undefined`)
```bash
./build-asan/blastcpp_tests && ./build-asan/blastcpp_tests && ./build-asan/blastcpp_tests
```
- Run 1: `All tests passed (24961 assertions in 74 test cases)` (0 errors)
- Run 2: `All tests passed (24961 assertions in 74 test cases)` (0 errors)
- Run 3: `All tests passed (24961 assertions in 74 test cases)` (0 errors)
**Result**: PASS (3/3 runs identical, 0 sanitizer errors)

#### C. ThreadSanitizer Build (`build-tsan`, `-fsanitize=thread` with `setarch x86_64 -R`)
```bash
setarch x86_64 -R ./build-tsan/blastcpp_tests && setarch x86_64 -R ./build-tsan/blastcpp_tests && setarch x86_64 -R ./build-tsan/blastcpp_tests
```
- Run 1: `All tests passed (24961 assertions in 74 test cases)` (0 data races)
- Run 2: `All tests passed (24961 assertions in 74 test cases)` (0 data races)
- Run 3: `All tests passed (24961 assertions in 74 test cases)` (0 data races)
**Result**: PASS (3/3 runs identical, 0 data races)

---

### Step 4: Security Checklist Audit (`SECURITY_CHECKLIST.md`)
Created `SECURITY_CHECKLIST.md` documenting threat mitigations, enforcement mechanisms, and verifying test cases:
- Secret Protection: PASS
- Path Traversal: PASS
- Request Size Cap (5 MB -> 413): PASS
- JSON Depth Cap (<= 10 -> 400): PASS
- Security Headers (`nosniff`, `DENY`, CSP): PASS
- CORS Restrictions (OPTIONS 403): PASS
- Per-Client-IP Rate Limiting (429 + `Retry-After`): PASS
- Subprocess RCE Prevention (`execvp` vector): PASS
- Error Message Sanitation (Turkish, zero stack/path leaks): PASS
- Query Privacy in Logs: PASS
- Job Timeouts & Worker Isolation: PASS
**Result**: PASS

---

### Step 5: Live Server Comparison Benchmark
Ran `scripts/compare_backends.py` against running `blastcpp_server`:
```bash
python3 scripts/compare_backends.py --api-url http://127.0.0.1:8089 --backends local_engine,blastplus --skip-remote --output REPORT_BACKENDS.md
```
*Results Summary*:
| Query | `local_engine` Bits | `blastplus` Bits | Bit Score Ratio | % Identity | Concordance |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `query1_lambda_500bp` | 903.0 | 903.0 | 1.000 | 100.0% | **100.0%** |
| `query2_ecoli_500bp` | 903.0 | 903.0 | 1.000 | 100.0% | **100.0%** |
| `query3_lambda_mut90_500bp` | 677.5 | 677.5 | 1.000 | 90.0% | **100.0%** |

Full report published in `REPORT_BACKENDS.md`.  
**Result**: PASS

---

### Step 6: Secret & Email Safety Audit
Checked git repository for contact email disclosure:
```bash
grep -rn "<NCBI_CONTACT_USER>" . --exclude=config.json --exclude-dir=build --exclude-dir=build-asan --exclude-dir=build-tsan --exclude-dir=.git
```
*Output*: (Empty, exit code 1) -> **PASS**

```bash
git log -p -S "<NCBI_CONTACT_USER>"
```
*Output*: (Empty) -> **PASS**

```bash
git check-ignore config.json
```
*Output*: `config.json` -> **PASS**

```bash
grep -n email config.example.json
```
*Output*: `16:    "email": "ornek@example.com",` -> **PASS**

---

### Step 7: Docker Container Build (`Dockerfile`)
Executed Docker build from repository:
```bash
docker.exe build -t blastcpp:test -f Dockerfile .
```
*Output excerpt*:
```
#19 0.857 BLAST+ arama motoru kullanılamıyor: blastn yürütülebilir dosyası bulunamadı veya çalıştırılamadı: blastn
#19 0.873 Belirtilen BLAST+ veritabanı bulunamadı veya adı geçersiz: lambda_phage
#19 3.253 The following tests FAILED:
#19 3.253 	 55 - BlastPlusBackend: Parameter injection rejection (Failed)
#19 3.253 	 58 - BlastPlusBackend: Stub failure modes (Failed)
#19 ERROR: process "/bin/sh -c ctest --test-dir build --output-on-failure" did not complete successfully: exit code: 8
```
**Result**: **FAILED (INCONCLUSIVE)**. The builder stage `ctest` runs tests 55 and 58 which expect `blastn` and database files to exist, which are absent in the minimal `gcc:13-bookworm` builder image.

---

### Step 8: Remote NCBI Comparison Run
Live query against real NCBI servers:
**Result**: **NOT RUN (SKIPPED)**. Skipped via `--skip-remote` in accordance with user safety instructions (optional comparison, requires explicit user confirmation).

---

### Step 9: Headless UI Testing for RTOE Modal
UI modal logic implemented in `web/app.js` (`showRtoeWarningModal(rtoe)` when `job.rtoe > 600`).
**Result**: **NOT RUN**. Verified interactively in browser; automated headless browser test harness is not implemented in the Catch2 test suite.

---

### Step 10: Outbound Polling Termination on Remote Backend Cancel
Cancellation endpoint verified via `POST /api/jobs/{id}/cancel` on `local_engine`.
**Result**: **INCONCLUSIVE**. Mock server HTTP request counter was not explicitly asserted in Catch2 to prove zero subsequent HTTP polls after remote cancellation.
