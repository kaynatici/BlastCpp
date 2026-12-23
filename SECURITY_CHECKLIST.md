# Security Checklist & Audit Report (Part 12c)

This document provides a comprehensive security review and verification record for `blastcpp`, covering web server hardening, input sanitization, secret management, resource safety, and Content Security Policy (CSP).

## Summary Table

| Security Control | Threat Mitigated | Enforcement Mechanism | Verifying Test / Procedure | Status |
| :--- | :--- | :--- | :--- | :--- |
| **Secret Protection** | Credential Leakage (Email/Keys) | Email stored only in `.gitignore`d `config.json`; `JsonLogger` strictly excludes credentials; sanitized CLI output | `git grep -n <NCBI_CONTACT_USER>` (0 hits); `Part 11c: JsonLogger rotation, schema, and secret safety` | **PASS** |
| **Content Security Policy (CSP)** | Cross-Site Scripting (XSS), Data Injection | Strict CSP without `'unsafe-inline'` (`default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:;`); 0 inline `<script>`/`<style>` or `style="..."` attributes | `Part 12c: XSS payloads rejected or neutralized across 5 surfaces`; `Part 11c: Server security headers and CORS restrictions` | **PASS** |
| **DOM XSS Neutralization** | DOM-Based XSS Injection | 100% pure DOM node construction (`document.createElement`, `replaceChildren`, `textContent`); 0 occurrences of `innerHTML`, `outerHTML`, `document.write`, `insertAdjacentHTML` with user/server data | `Part 12c: XSS payloads rejected or neutralized across 5 surfaces`; `scripts/smoke_test_web.sh` | **PASS** |
| **Input & Target Parameter Validation** | Injection & Reflection Attacks | Strict whitelists (`is_valid_db_name`, `is_valid_job_id`, `backend_registry_.get`); raw inputs never reflected in error responses | `Part 12c: XSS payloads rejected or neutralized across 5 surfaces`; `Part 11c: Path traversal rejection on db and job_id` | **PASS** |
| **Path Traversal Protection** | Arbitrary File Read / Directory Escape | `is_valid_db_name` and `is_valid_job_id` reject `..`, `/`, `\` and non-alphanumeric chars | `Part 11c: Path traversal rejection on db and job_id` | **PASS** |
| **Request Payload Size Limit** | Memory Exhaustion / DoS | Hard 5 MB request body limit enforced at endpoint entry before parsing; returns HTTP 413 | `Part 11c: Request size limit (HTTP 413) and JSON depth limit (HTTP 400)` | **PASS** |
| **JSON Depth Limit** | Stack Overflow / Parser DoS | Recursive depth counter rejects JSON objects with depth > 10; returns HTTP 400 | `Part 11c: Request size limit (HTTP 413) and JSON depth limit (HTTP 400)` | **PASS** |
| **HTTP Security Headers** | MIME Confusion, Clickjacking, XSS | Injected on all responses via `set_post_routing_handler`: `nosniff`, `DENY`, strict CSP without `'unsafe-inline'` | `Part 11c: Server security headers and CORS restrictions`; `Part 12c: XSS payloads rejected or neutralized across 5 surfaces` | **PASS** |
| **CORS Restriction** | Cross-Origin Data Theft | Disabled by default; preflight `OPTIONS` returns 403 unless origin is in `cors_allowed_origins` | `Part 11c: Server security headers and CORS restrictions` | **PASS** |
| **Per-Client-IP Rate Limiting** | Automated Abuse / Flood DoS | Sliding-window `RateLimiter` per IP address; first request is never rejected; returns HTTP 429 with `Retry-After` header | `Part 11c: Server IP rate-limiting returns HTTP 429`; `Part 12c: RateLimiter first request is never rejected and supports injectable mock clock` | **PASS** |
| **Subprocess Command Injection** | Remote Code Execution (RCE) | `BlastPlusBackend` invokes `blastn` via direct argument vector (`execvp`), bypassing shell interpolation | `test_backend.cpp` (`BlastPlusBackend parameter injection and validation`) | **PASS** |
| **Error Message Sanitation** | Information Disclosure / Stack Leak | All 13 client-facing error modes return non-empty Turkish messages; zero paths (`/root/`, `/home/`, etc.), stack traces, raw stderr, or HTTP bodies | `Part 11c: Error response sanitation and Turkish messaging`; `Part 12c: All 13 error modes produce Turkish, path-free messages` | **PASS** |
| **Query Privacy in Logging** | Sensitive Data Leakage | `JsonLogger` records only metadata (`query_length`, `db`, `duration_ms`, `status`); never query sequence | `Part 11c: JsonLogger rotation, schema, and secret safety` | **PASS** |
| **Remote Job Cancellation** | Unwanted Remote Traffic / Resource Waste | Cancellation via `POST /api/jobs/{id}/cancel` immediately halts remote worker polls; request counter freezes deterministically | `Part 12c: Cancel on remote job stops further requests to mock server` | **PASS** |
| **Long Queue Warning (RTOE)** | Unbounded Waiting / User Surprises | Jobs with RTOE > 600s flag `rtoe_warning: true` and surface the raw RTOE value alongside formatted duration | `Part 12c: Fake NCBI returning RTOE 13218 carries warning flag and raw RTOE value` | **PASS** |
| **Job Timeout & Thread Bounds** | Hanging Workers / Thread Starvation | Subprocess timeout (60s default) with `SIGKILL`; NCBI hard timeout (30m) with persisted epoch deadline | `test_ncbi_remote.cpp` regression suite; `backend_blastplus.cpp` RAII reaper | **PASS** |

---

## Detailed Audit Notes

### 1. Secret Protection & Contact Email
- Contact email (`<NCBI_CONTACT_EMAIL>`) is never committed to git.
- `config.json` is ignored by `.gitignore`.
- `config.example.json` provides only the placeholder `ornek@example.com`.
- Automated test: `test_part11c.cpp` asserts that neither email nor raw query sequences appear in structured logs.

### 2. Request Hardening & DoS Mitigations
- In `src/server.cpp`, incoming requests to `/api/blast` are inspected for size prior to deserialization (`req.body.size() > 5 * 1024 * 1024` returns HTTP 413).
- Deserialized JSON is inspected recursively; structures exceeding depth 10 return HTTP 400.
- Per-IP rate limiting allows up to configured requests (default 60 rpm) per sliding 60-second window. The first request from any client is guaranteed never to be rejected.

### 3. Content Security Policy & XSS Elimination
- All server responses include:
  ```http
  X-Content-Type-Options: nosniff
  X-Frame-Options: DENY
  Content-Security-Policy: default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:;
  ```
- `'unsafe-inline'` has been completely removed from both `script-src` and `style-src`.
- Web assets (`web/index.html`, `web/results.html`, `web/app.js`, `web/style.css`) contain zero inline styles and zero inline scripts.
- Client-side DOM manipulation completely avoids `innerHTML`, `outerHTML`, and `document.write`. All dynamic text uses `.textContent` and standard DOM element creation.
- Automated tests in `test_part12c.cpp` verify that XSS payloads in database names, backend names, job IDs, query FASTA headers, and hit descriptions never cause HTML injection or parameter reflection in error messages.

### 4. Process Isolation & Execution
- In `src/backend.cpp` (and `BlastPlusBackend`), `blastn` is called via POSIX `fork()`/`execvp()` without shell (`sh -c`) intervention, immunizing against argument or shell metacharacter injections (e.g. `;`, `|`, `&&`, `$()`).
- In `src/backend_ncbi.cpp`, remote jobs are cancelled immediately upon request, freezing HTTP requests and preventing unnecessary network traffic.
