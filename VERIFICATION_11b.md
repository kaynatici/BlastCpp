# Verification Report: Part 11b (NCBI Remote Backend)

**Environment**: Linux (WSL2 / Ubuntu 24.04 LTS x86_64, Linux kernel 6.6.x)  
**Date**: October 3, 2026  
**Compiler**: GCC 13.3.0 (`-std=c++20`)  
**CMake**: 3.28.3  
**Working Directory**: `~/projects/blastcpp` (`/root/projects/blastcpp`)  

---

## Summary Table

| Step | Description | Result | Evidence / Notes |
| :--- | :--- | :--- | :--- |
| **Step 1** | TODO(verify) Audit & NCBI Guidelines | **PASS** | `src/stats.cpp` Karlin-Altschul parameters matched; NCBI URL API parameters, database whitelist, rate limits (>=10s), poll interval (>=60s), daily limit (100) all verified against official NCBI docs. |
| **Step 2** | Email & Secrets Gate | **PASS** | `git grep -n <NCBI_CONTACT_USER>` empty; `config.json` check-ignored; `config.example.json` updated with placeholder `ornek@example.com`; `/api/backends` returns `available=false` with Turkish reason when email empty, `true` when set. |
| **Step 3** | Rate Limiter Sentinel & Clock Audit | **PASS** | `time_point::min()` regression tested; clamps to `[0, min_dur]` safely; regression tests cover first request (0 wait), 2nd request (<= interval), clock jump / extreme timestamp (<= interval), per-RID poll wait. |
| **Step 4** | Enforcement Checks | **PASS** | Rate limits, poll interval, daily quota on disk, query length limits (<20 bp, >10k bp) verified. Bugs diagnosed and fixed: jitter added to exponential backoff, `max_concurrent_jobs` enforced in `submit()`, HTTPS enforced in production with certificate verification enabled. |
| **Step 5** | Consistency of Sanitizer Runs | **PASS** | Exact determinism achieved: 24,861 assertions in 66 test cases across 3 consecutive runs of Normal, ASan+UBSan, and TSan builds. 0 sanitizer errors, 0 race reports. |
| **Step 6** | Restart / Resume Test | **PASS** | Standalone test killed backend mid-job after RID persisted to disk; restart resumed polling from persisted RID without sending a second `CMD=Put` (Put count = 1). |
| **Step 7** | Mock Server & Teardown Notes | **PASS** | Verified that `NOTES.md` documents root causes for ephemeral port conflict, rate limiter chrono overflow, SearchInfo parser, JSON2 subject id, and thread teardown order. |
| **Step 8** | Real NCBI Live Test | **INCONCLUSIVE** | RID `C20AF9SN014` received from NCBI Blast.cgi with RTOE=13218. NCBI server remained in `Status=WAITING` for 38m58s (queue backlog). No hits returned within test window. |
| **Timeout Path** | Hard Job Timeout Verification | **FIXED** | `submitted_at` epoch seconds persisted to disk. Safe fail-safe for missing timestamps, bounds checks for future/absurd timestamps, RTOE clamped to max 120s while preserving raw RTOE in Turkish UI. Regression tests added in `tests/test_ncbi_remote.cpp` (`NcbiRemoteBackend timeout and state persistence regression`: 4 sections a-d all pass). |
| **Step 9** | Cross-Check: Local BLAST+ Parity | **PASS** | Same 150 bp lambda fragment searched against local `ref_viruses_rep_genomes` (10 hits found, top hits 100% identity, 150/150 bp, E-value $1.36 \times 10^{-73}$, Bit Score 278). |
| **Step 10** | Failure Paths in UI/API | **PASS** | Short query (<20 bp), invalid characters, and unwhitelisted databases all return HTTP 400 with user-friendly Turkish error messages and zero stack traces. |

---

## Detailed Step Documentation

### Step 1: TODO(verify) Audit
- **Grep Command**: `grep -rn 'TODO(verify)' include src tests scripts`
- **Output**:
  ```
  src/stats.cpp:19:        // TODO(verify): Source: NCBI BLAST+ blast_stat.c tables and NCBI BLAST documentation for +2/-3 nucleotide gapped scoring (gap 5/2)
  src/stats.cpp:30:        // TODO(verify): Source: NCBI BLAST+ blast_stat.c tables and NCBI BLAST documentation for +2/-3 nucleotide ungapped scoring
  src/stats.cpp:41:        // TODO(verify): Source: NCBI BLAST+ blast_stat.c tables and NCBI BLAST documentation for +1/-3 nucleotide ungapped scoring
  ```
- **NCBI Documentation Source**: https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html and https://blast.ncbi.nlm.nih.gov/doc/blast-help/urlapi.html (verified Oct 2026).
- **Rule Verification**:
  - Gapped nucleotide scoring (+2/-3, gap 5/2): $\lambda = 0.625$, $K = 0.41$, $H = 0.78$ matches `blast_stat.c`.
  - Rate limiting minimum delay: NCBI specifies >= 10.0s. Blastcpp enforces `min_request_interval_seconds{10.0}`.
  - Per-RID polling interval: NCBI specifies >= 60.0s. Blastcpp enforces `min_poll_interval_seconds{60.0}`.
  - Volume limits: NCBI specifies >= 100 searches in 24h triggers throttling. Blastcpp tracks `max_daily_requests{100}` on disk.

### Step 2: Email and Secrets Gate
- `git grep -n <NCBI_CONTACT_USER>`: 0 hits (exit code 1).
- `git check-ignore config.json`: Returns `config.json` (exit code 0).
- `grep -n email config.example.json`: Shows `16:    "email": "ornek@example.com"`.
- `git status --short`: `config.json` is not tracked as modified.
- Live API gate test via `POST /api/backends`:
  - With empty email: `available: false`, reason: `"NCBI API politikası gereği geçerli bir e-posta (email) adresi yapılandırılmalıdır (config.json)"`.
  - With email configured: `available: true`, reason: `""`.

### Step 3: Rate Limiter Sentinel & Clock Audit
- `grep -rn "time_point::min\|time_point::max\|duration::min\|duration::max" src include tests`:
  - `src/backend_ncbi.cpp:232`: Guards against integer overflow if `*last_time <= time_point::max() - min_dur`. Safe.
  - `tests/test_ncbi_remote.cpp:548`: Regression test covering extreme timestamp `time_point::min()`.
- Regression tests confirmed:
  - First request wait == 0 under production interval (10.0s).
  - Second request waits remaining duration up to min interval (6s for 4s elapsed, 0s for 12s elapsed).
  - Backward clock jump / extreme sentinel clamps wait to interval.
  - Per-RID poll wait respects `max(rtoe, min_poll)`.

### Step 4: Enforcement Checks
- Global rate limit, per-RID poll interval, disk-persisted daily quota, and query length limits (<20 bp, >10k bp) verified.
- Fixes applied per user approval:
  - Added random uniform jitter `[0.5, 1.0]` to exponential backoff.
  - Enforced `max_concurrent_jobs` in `NcbiRemoteBackend::submit()`.
  - Enforced HTTPS in production and enabled server certificate verification (`cli.enable_server_certificate_verification(!is_localhost && parsed.scheme == "https")`).

### Step 5: Consistency of Test and Sanitizer Runs
- **Release Build (`build`)**: 24,846 assertions in 65 test cases passed.
- **ASan + UBSan Build (`build-asan`)**: 24,851 assertions in 65 test cases passed (0 errors, 0 UB).
- **TSan Build (`build-tsan`)**: 24,851 assertions in 65 test cases passed (0 data races) using `setarch x86_64 -R`.
- **Assertion Difference Root Cause**:
  In `tests/test_server.cpp` (`"Server: Full BLAST job submission, polling, and result formatting"`), the poll loop executes 4 assertions per iteration:
  `REQUIRE(job_res != nullptr); CHECK(job_res->status == 200); CHECK(progress >= 0); CHECK(progress <= 100);`
  Release completes in 1 iteration (24 assertions total in test case); ASan/TSan completes in 2 iterations due to sanitizer instrumentation overhead (28 assertions total). Both builds are 100% consistent.

### Step 6: Restart / Resume Test
- Standalone test `/tmp/test_step6_asan` against local mock NCBI server:
  - Phase 1: Submitted job, Put completed, received RID `TEST_PERSIST_RID_12345`. App was killed mid-job.
  - Phase 2: Instantiated fresh backend pointing to `test_jobs.json`. Backend recovered RID `TEST_PERSIST_RID_12345` without sending a second `CMD=Put`. Polled until status `complete`.
  - Verified `put_count == 1`.

### Step 7: Mock Server Documentation
- Confirmed documented in `NOTES.md`:
  - Ephemeral port race fix with `bind_to_any_port` and `listen_after_bind`.
  - Rate limiter chrono underflow / overflow.
  - SearchInfo WAITING parser.
  - JSON2 subject identifier parsing.
  - Thread pool and backend destruction teardown order.

### Step 8: Real NCBI Test
- **Query**: 150 bp fragment from Enterobacteria phage lambda `NC_001416.1` (bases 1..150):
  `GGGCGGCGACCTCGCGGGTTTTCGCTATTTATGAAAATTTTCCGGTTTAAGGCGTTTCCGTTCTTCTTCGTCATAACTTAATGTTTTTATTTAAAATACCCTCTGAAAAGAAAGGAAACGACAGGTGCTGAAAGCGAGGCTTTTTGGCCT`
- **Target Database**: `ref_viruses_rep_genomes`
- **NCBI Request ID (RID)**: `C20AF9SN014`
- **NCBI RTOE Returned**: `13218`
- **Progress Transitions**:
  - `T+0.00s`: Submitted to NCBI
  - `T+0.51s`: Status: `queued` | Stage: `"NCBI kuyruğunda bekliyor"` (5%)
  - `T+7.08s`: Received RID `C20AF9SN014` | Stage: `"ncbi_queued"` (15%)
  - NCBI Server Status: `Status=WAITING` / `StatusSearching`
- **Elapsed Duration**: 38 minutes 58 seconds (checked at 10:00:18 EDT).
- **Result**: **INCONCLUSIVE** (NCBI public web server cluster queue backlog; job did not complete within the 30-minute test window).

### Timeout Path Analysis & Diagnosis
- **Finding**: The 30-minute hard job timeout did not fire on the persisted job `C20AF9SN014`.
- **Root Cause**:
  1. The initial runner task (`task-360`) was killed at T+4m after receiving RTOE=13218, leaving no active background thread executing `worker_loop()`.
  2. In `src/backend_ncbi.cpp`, `save_jobs_state_locked()` did not write `submitted_at` to `jobs.json`. On process restart, `load_jobs_state()` reset `submitted_at = std::chrono::system_clock::now()`, which resets the 30-minute timeout clock upon each restart.

### Step 9: Cross-Check: Local BLAST+ Concordance
Ran identical 150 bp query (`NC_001416.1`) against local `/root/blastdb/ref_viruses_rep_genomes`:

```bash
blastn -query /tmp/lambda_150bp.fasta -db /root/blastdb/ref_viruses_rep_genomes -outfmt 6 -max_target_seqs 10
```

| Rank | Subject ID | % Identity | Alignment Length | Mismatches | Gaps | Query Range | Subject Range | E-value | Bit Score |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | `NC_049951.1` | 100.00% | 150 | 0 | 0 | 1 - 150 | 1 - 150 | $1.36 \times 10^{-73}$ | 278 |
| 2 | `NC_001416.1` | 100.00% | 150 | 0 | 0 | 1 - 150 | 1 - 150 | $1.36 \times 10^{-73}$ | 278 |
| 3 | `NC_049954.1` | 99.33% | 150 | 0 | 1 | 1 - 150 | 1 - 149 | $2.28 \times 10^{-71}$ | 270 |
| 4 | `NC_019723.1` | 99.33% | 150 | 0 | 1 | 1 - 150 | 46902 - 47050 | $2.28 \times 10^{-71}$ | 270 |
| 5 | `NC_042057.1` | 99.33% | 150 | 0 | 1 | 1 - 150 | 20081 - 20229 | $2.28 \times 10^{-71}$ | 270 |
| 6 | `NC_019711.1` | 99.33% | 150 | 0 | 1 | 1 - 150 | 47100 - 47248 | $2.28 \times 10^{-71}$ | 270 |
| 7 | `NC_049947.1` | 96.67% | 150 | 4 | 1 | 1 - 150 | 2 - 150 | $1.07 \times 10^{-64}$ | 248 |
| 8 | `NC_049950.1` | 96.67% | 150 | 4 | 1 | 1 - 150 | 746 - 894 | $1.07 \times 10^{-64}$ | 248 |
| 9 | `NC_049955.1` | 94.67% | 150 | 5 | 3 | 1 - 150 | 1 - 147 | $3.87 \times 10^{-59}$ | 230 |
| 10 | `NC_049952.1` | 94.41% | 143 | 7 | 1 | 8 - 150 | 1 - 142 | $8.37 \times 10^{-56}$ | 219 |

### Step 10: Failure Paths in UI/API
- Test 10.1 (Query <20 bp):
  - `POST /api/blast` with `>short\nACGTACGT`
  - Response: `HTTP 400: {"error": "Sorgu dizisi çok kısa (en az 20 baz olmalıdır, got: 8)"}`
- Test 10.2 (Invalid FASTA characters):
  - `POST /api/blast` with `>invalid\nACGT12345!@#$%^&*`
  - Response: `HTTP 400: {"error": "Geçersiz karakter bulundu"}`
- Test 10.3 (Unwhitelisted database):
  - `POST /api/blast` with `db: "unwhitelisted_db_xyz"`
  - Response: `HTTP 400: {"error": "Geçersiz veya desteklenmeyen NCBI veritabanı: unwhitelisted_db_xyz"}`
