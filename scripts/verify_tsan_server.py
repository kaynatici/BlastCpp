#!/usr/bin/env python3
import json
import urllib.request
import time
import subprocess
import os
import concurrent.futures

def run_concurrent_blastplus_test():
    print("Starting build-tsan/blastcpp_server on port 8081...")
    
    # Kill any existing server on 8081
    subprocess.run(["killall", "blastcpp_server"], stderr=subprocess.DEVNULL)
    time.sleep(1)

    log_file = open("tsan.log", "w")
    proc = subprocess.Popen([
        "./build-tsan/blastcpp_server",
        "--data-dir", "data",
        "--port", "8081",
        "--config", "config.json",
        "--blastdb-dir", "/root/blastdb"
    ], stdout=log_file, stderr=subprocess.STDOUT)

    time.sleep(2) # Give server time to bind and load
    print("Server started, submitting 8 concurrent jobs with backend=blastplus...")

    query = open("q_lambda.fasta").read()
    
    def submit_and_poll(job_idx):
        payload = json.dumps({
            "backend": "blastplus",
            "db": "lambda_phage",
            "query": query,
            "evalue": 10.0,
            "word_size": 11
        }).encode("utf-8")

        req = urllib.request.Request("http://localhost:8081/api/blast", data=payload, headers={"Content-Type": "application/json"})
        resp = json.loads(urllib.request.urlopen(req).read().decode("utf-8"))
        job_id = resp["job_id"]
        
        for _ in range(60):
            poll = json.loads(urllib.request.urlopen(f"http://localhost:8081/api/jobs/{job_id}").read().decode("utf-8"))
            if poll.get("status") in ["done", "error"]:
                return (job_idx, job_id, poll.get("status"))
            time.sleep(0.1)
        return (job_idx, job_id, "timeout")

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as executor:
        futures = [executor.submit(submit_and_poll, i) for i in range(8)]
        results = [f.result() for f in concurrent.futures.as_completed(futures)]

    print(f"All 8 jobs completed: {results}")

    # Stop server gracefully with SIGTERM
    print("Stopping server with SIGTERM...")
    proc.terminate()
    try:
        proc.wait(timeout=5)
    except subprocess.TimeoutExpired:
        proc.kill()
        proc.wait()

    log_file.close()

    # Check for ThreadSanitizer warnings in tsan.log
    with open("tsan.log") as f:
        log_content = f.read()

    tsan_count = log_content.count("ThreadSanitizer")
    print(f"tsan.log ThreadSanitizer occurrences: {tsan_count}")
    print("--- tsan.log snippet ---")
    print("\n".join(log_content.splitlines()[-20:]))

if __name__ == "__main__":
    run_concurrent_blastplus_test()
