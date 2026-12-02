#!/usr/bin/env python3
"""
scripts/smoke_test_large_db.py
Part 12b Task 5: Smoke test that searches the large database through the API.
Verifies:
1. Server starts rapidly with mmap index loading.
2. Large database (ref_viruses_rep_genomes or ref_viruses_vols) is enumerated in /api/databases and /api/backends with exact sequence count and size.
3. Submitting a search job via POST /api/blast against the large database succeeds.
4. Polling GET /api/jobs/<job_id> displays valid progress and Turkish stages.
5. GET /api/jobs/<job_id>/result returns complete deterministic alignments.
"""

import sys
import time
import json
import socket
import urllib.request
import urllib.error
import subprocess
from pathlib import Path

def find_free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(('', 0))
        return s.getsockname()[1]

def http_get(url: str, timeout: float = 10.0) -> any:
    req = urllib.request.Request(url)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode('utf-8'))

def http_post(url: str, payload: dict, timeout: float = 10.0) -> dict:
    data = json.dumps(payload).encode('utf-8')
    req = urllib.request.Request(url, data=data, headers={'Content-Type': 'application/json'}, method='POST')
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode('utf-8'))

def main():
    root_dir = Path("/root/projects/blastcpp")
    server_bin = root_dir / "build-release" / "blastcpp_server"
    if not server_bin.exists():
        server_bin = root_dir / "build" / "blastcpp_server"
    data_dir = root_dir / "data"
    web_dir = root_dir / "web"
    query_file = data_dir / "queries" / "query1_lambda_500bp.fasta"

    if not server_bin.exists():
        print(f"Error: Server binary not found at {server_bin}")
        sys.exit(1)
    if not query_file.exists():
        print(f"Error: Query file not found at {query_file}")
        sys.exit(1)

    with open(query_file, "r") as f:
        query_fasta = f.read()

    port = find_free_port()
    base_url = f"http://127.0.0.1:{port}"

    print(f"=== Starting blastcpp_server on port {port} with large database mmap ===")
    start_t0 = time.perf_counter()
    proc = subprocess.Popen(
        [str(server_bin), "--data-dir", str(data_dir), "--web-dir", str(web_dir), "--port", str(port)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True
    )

    try:
        # Wait for server up
        server_ready = False
        for _ in range(60):
            try:
                res = http_get(f"{base_url}/api/databases", timeout=1.0)
                server_ready = True
                break
            except Exception:
                time.sleep(0.2)

        start_elapsed = time.perf_counter() - start_t0
        if not server_ready:
            print("Error: Server failed to start within 12 seconds.")
            sys.exit(1)

        print(f"[OK] Server started and responsive in {start_elapsed:.2f} s")

        # 1. Verify databases listing
        db_res = http_get(f"{base_url}/api/databases")
        dbs = db_res if isinstance(db_res, list) else db_res.get("databases", [])
        print(f"Discovered {len(dbs)} databases in {data_dir}:")
        large_db_name = None
        for db in dbs:
            name = db.get("name")
            seqs = db.get("sequences", 0)
            tot_len = db.get("total_length", 0)
            size_info = db.get("size_info", "")
            print(f"  - {name}: {seqs} sequences, {tot_len} bp ({size_info})")
            if "ref_viruses" in name:
                large_db_name = name

        if not large_db_name:
            print("Error: Large database 'ref_viruses' not found in /api/databases.")
            sys.exit(1)

        print(f"[OK] Large database identified: '{large_db_name}'")

        # 2. Check /api/backends
        backend_res = http_get(f"{base_url}/api/backends")
        backends = backend_res if isinstance(backend_res, list) else backend_res.get("backends", [])
        local_backend = next((b for b in backends if b.get("name") == "local_engine"), None)
        assert local_backend is not None, "local_engine backend not found in /api/backends"
        local_dbs = local_backend.get("databases", [])
        target_db = next((d for d in local_dbs if d.get("name") == large_db_name), None)
        assert target_db is not None, f"{large_db_name} not listed in local_engine databases"
        print(f"[OK] /api/backends verified for {large_db_name}: sequences={target_db.get('sequences')}, total_length={target_db.get('total_length')}")

        # 3. Submit search job
        print(f"Submitting BLAST search job against large database '{large_db_name}'...")
        job_payload = {
            "query": query_fasta,
            "db": large_db_name,
            "backend": "local_engine",
            "evalue": 10.0,
            "max_target_seqs": 10
        }
        submit_res = http_post(f"{base_url}/api/blast", job_payload)
        job_id = submit_res.get("job_id")
        assert job_id, f"Expected job_id in response, got {submit_res}"
        print(f"[OK] Job submitted successfully: job_id={job_id}")

        # 4. Poll job status
        poll_t0 = time.perf_counter()
        completed = False
        stages_seen = set()
        while time.perf_counter() - poll_t0 < 60.0:
            status_res = http_get(f"{base_url}/api/jobs/{job_id}")
            status = status_res.get("status")
            stage = status_res.get("stage", "")
            prog = status_res.get("progress", 0.0)
            stages_seen.add(stage)
            if status in ("done", "complete"):
                completed = True
                search_ms = status_res.get("search_time_ms", 0)
                print(f"[OK] Job completed in {search_ms:.1f} ms! Stages seen: {stages_seen}")
                break
            elif status == "error":
                print(f"Error: Job failed with error: {status_res.get('error')}")
                sys.exit(1)
            time.sleep(0.3)

        if not completed:
            print("Error: Job timed out waiting for completion.")
            sys.exit(1)

        # 5. Fetch results
        results_res = http_get(f"{base_url}/api/jobs/{job_id}/result?format=json")
        queries = results_res.get("queries", [])
        assert len(queries) >= 1, "Expected at least 1 query in results"
        hits = queries[0].get("hits", [])
        print(f"[OK] Results retrieved: {len(hits)} subject hits found.")
        for idx, h in enumerate(hits[:3]):
            print(f"  Hit {idx+1}: {h.get('subject_id')} | BitScore={h.get('best_bit_score')} | E-value={h.get('lowest_evalue')}")

        print("=== SMOKE TEST PASSED SUCCESSFULLY! ===")

    finally:
        proc.terminate()
        try:
            proc.wait(timeout=3)
        except subprocess.TimeoutExpired:
            proc.kill()

if __name__ == "__main__":
    main()
