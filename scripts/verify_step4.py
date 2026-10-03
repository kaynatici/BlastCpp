#!/usr/bin/env python3
import json
import urllib.request
import time
import subprocess
import os

def test_search():
    query = open("q_lambda.fasta").read()
    payload = json.dumps({
        "backend": "blastplus",
        "db": "lambda_phage",
        "query": query,
        "evalue": 10.0,
        "word_size": 11
    }).encode("utf-8")

    req = urllib.request.Request("http://localhost:8080/api/blast", data=payload, headers={"Content-Type": "application/json"})
    try:
        resp = json.loads(urllib.request.urlopen(req).read().decode("utf-8"))
        job_id = resp["job_id"]
        print(f"Submitted Job ID: {job_id}")
    except urllib.error.HTTPError as e:
        print("HTTP Error:", e.code, e.read().decode("utf-8"))
        return None, None

    for _ in range(50):
        poll = json.loads(urllib.request.urlopen(f"http://localhost:8080/api/jobs/{job_id}").read().decode("utf-8"))
        print(f"Job status: {poll.get('status')}, progress: {poll.get('progress')}, stage: {poll.get('stage')}")
        if poll.get("status") in ["done", "error"]:
            break
        time.sleep(0.1)

    result_json = json.loads(urllib.request.urlopen(f"http://localhost:8080/api/jobs/{job_id}/result?format=json").read().decode("utf-8"))
    result_tsv = urllib.request.urlopen(f"http://localhost:8080/api/jobs/{job_id}/result?format=tsv").read().decode("utf-8")
    
    print("\n=== WEB / API RESULT (TSV) ===")
    print(result_tsv.strip())

    print("\n=== DIRECT CLI BLASTN RESULT ===")
    cli_out = subprocess.check_output([
        "/usr/bin/blastn",
        "-query", "q_lambda.fasta",
        "-db", "lambda_phage",
        "-outfmt", "6",
        "-evalue", "10",
        "-word_size", "11"
    ], env=dict(os.environ, BLASTDB="/root/blastdb")).decode("utf-8")
    print(cli_out.strip())

    return result_tsv, cli_out

def test_negative_paths():
    print("\n=== TESTING NEGATIVE PATHS ===")
    
    # 1. Invalid characters in query
    payload = json.dumps({
        "backend": "blastplus",
        "db": "lambda_phage",
        "query": ">test\nACGT12345ZZZ$$$"
    }).encode("utf-8")
    try:
        req = urllib.request.Request("http://localhost:8080/api/blast", data=payload, headers={"Content-Type": "application/json"})
        urllib.request.urlopen(req)
        print("[FAIL] Invalid query was accepted!")
    except urllib.error.HTTPError as e:
        err_msg = json.loads(e.read().decode("utf-8"))
        print(f"[PASS] Invalid query returned HTTP {e.code}: {err_msg}")

    # 2. Non-existent database
    payload = json.dumps({
        "backend": "blastplus",
        "db": "non_existent_db_xyz",
        "query": open("q_lambda.fasta").read()
    }).encode("utf-8")
    try:
        req = urllib.request.Request("http://localhost:8080/api/blast", data=payload, headers={"Content-Type": "application/json"})
        urllib.request.urlopen(req)
        print("[FAIL] Non-existent database was accepted!")
    except urllib.error.HTTPError as e:
        err_msg = json.loads(e.read().decode("utf-8"))
        print(f"[PASS] Nonexistent DB returned HTTP {e.code}: {err_msg}")

    # 3. Injection attempt
    if os.path.exists("/tmp/pwned"):
        os.remove("/tmp/pwned")

    for injection in ["x; touch /tmp/pwned", "$(id)", "../../etc/passwd"]:
        payload = json.dumps({
            "backend": "blastplus",
            "db": injection,
            "query": open("q_lambda.fasta").read()
        }).encode("utf-8")

        try:
            req = urllib.request.Request("http://localhost:8080/api/blast", data=payload, headers={"Content-Type": "application/json"})
            urllib.request.urlopen(req)
            print(f"[FAIL] Injection '{injection}' was accepted!")
        except urllib.error.HTTPError as e:
            err_msg = json.loads(e.read().decode("utf-8"))
            print(f"[PASS] Injection '{injection}' returned HTTP {e.code}: {err_msg}")

    pwned_exists = os.path.exists("/tmp/pwned")
    print(f"Check /tmp/pwned exists: {pwned_exists} (Must be False -> {'PASS' if not pwned_exists else 'FAIL'})")

if __name__ == "__main__":
    test_search()
    test_negative_paths()
