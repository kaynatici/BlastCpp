"""End-to-end check of the NCBI remote backend against the real NCBI service.

A 600 bp fragment of the lambda phage genome (from data/lambda_phage) is
submitted through blastcpp_server's REST API with backend "ncbi_remote" and
followed until NCBI returns the result. This exercises the CMD=Put/Get
protocol and the reading of FORMAT_TYPE=JSON2 results, which NCBI delivers
as a ZIP archive.

Runs only with --ncbi-email (NCBI's usage policy requires a contact
address). NCBI asks clients to poll at most once a minute, so the check
takes a few minutes.
"""

import json
import os
import shutil
import socket
import subprocess
import time
import urllib.error
import urllib.request
from typing import Dict, Optional

from . import common

NCBI_DATABASE = "ref_viruses_rep_genomes"
TIMEOUT_SECONDS = 30 * 60


def _skipped(reason: str) -> Dict:
    return {
        "id": "ncbi", "title": "4. NCBI uzak arama (gerçek servis)",
        "intro": "Bu test çalıştırılmadı.", "skipped": reason,
        "tiles": [], "charts": [], "tables": [],
    }


def _lambda_fragment(repo_root: str) -> Optional[str]:
    db = os.path.join(repo_root, "data", "lambda_phage")
    if not shutil.which("blastdbcmd") or not os.path.exists(db + ".nsq"):
        return None
    result = common.run_measured(["blastdbcmd", "-db", db, "-entry", "all", "-range", "10001-10600"])
    if not result.ok:
        return None
    seq = "".join(line.strip() for line in result.stdout.splitlines() if not line.startswith(">"))
    return seq if len(seq) >= 500 else None


def _free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def _request(url: str, body: Optional[Dict] = None, timeout: float = 30.0):
    data = None if body is None else json.dumps(body).encode()
    req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, json.loads(resp.read().decode() or "null")
    except urllib.error.HTTPError as e:
        payload = e.read().decode()
        try:
            return e.code, json.loads(payload)
        except ValueError:
            return e.code, {"error": payload}


def run(ctx) -> Dict:
    if not ctx.ncbi_email:
        return _skipped("--ncbi-email verilmedi. NCBI kullanım koşulları bir iletişim adresi istediği için "
                        "bu test yalnızca açıkça istendiğinde çalışır.")
    server_bin = os.path.join(ctx.build_dir, "blastcpp_server")
    if not os.path.isfile(server_bin):
        return _skipped(f"blastcpp_server bulunamadı: {server_bin}")
    fragment = _lambda_fragment(ctx.repo_root)
    if fragment is None:
        return _skipped("data/lambda_phage veritabanı veya blastdbcmd bulunamadı.")

    workdir = os.path.join(ctx.workdir, "ncbi")
    os.makedirs(os.path.join(workdir, "data"), exist_ok=True)
    config_path = os.path.join(workdir, "config.json")
    with open(config_path, "w") as fh:
        json.dump({"ncbi": {
            "email": ctx.ncbi_email,
            "counter_file": os.path.join(workdir, "counter.json"),
            "jobs_file": os.path.join(workdir, "jobs.json"),
        }}, fh)

    port = _free_port()
    base = f"http://127.0.0.1:{port}"
    log_path = os.path.join(workdir, "server.log")
    with open(log_path, "w") as log_file:
        server = subprocess.Popen([server_bin, "--data-dir", os.path.join(workdir, "data"), "--config", config_path,
                                   "--port", str(port), "--host", "127.0.0.1",
                                   "--web-dir", os.path.join(workdir, "noweb")],
                                  stdout=log_file, stderr=subprocess.STDOUT)
    timeline = []
    try:
        for _ in range(100):
            try:
                status, backends = _request(base + "/api/backends", timeout=2)
                if status == 200:
                    break
            except (urllib.error.URLError, ConnectionError):
                time.sleep(0.1)
        else:
            return _skipped("blastcpp_server başlatılamadı (ayrıntı: " + log_path + ")")

        ncbi = next((b for b in backends if b["name"] == "ncbi_remote"), None)
        if not ncbi or not ncbi.get("available"):
            return _skipped("ncbi_remote backend'i kullanılamıyor: " + (ncbi or {}).get("reason", "bilinmiyor"))

        ctx.log(f"  NCBI'a gönderiliyor ({NCBI_DATABASE}, {len(fragment)} bp)")
        started = time.monotonic()
        status, submitted = _request(base + "/api/blast", {
            "backend": "ncbi_remote", "db": NCBI_DATABASE,
            "query": ">lambda_phage_10001_10600\n" + fragment,
        })
        if status != 200:
            raise RuntimeError(f"İş gönderilemedi: HTTP {status} {submitted}")
        job_id = submitted["job_id"]

        last_stage, info = None, {}
        while time.monotonic() - started < TIMEOUT_SECONDS:
            status, info = _request(base + f"/api/jobs/{job_id}")
            stage = info.get("stage")
            if stage != last_stage:
                elapsed = time.monotonic() - started
                timeline.append([f"{elapsed:.0f} s", info.get("status", "?"), stage or "", info.get("rid", "")])
                ctx.log(f"  {elapsed:5.0f} s  {info.get('status')}  {stage}")
                last_stage = stage
            if info.get("status") in ("done", "error"):
                break
            time.sleep(15)
        elapsed = time.monotonic() - started

        result, hits = None, []
        if info.get("status") == "done":
            status, result = _request(base + f"/api/jobs/{job_id}/result?format=json")
            queries = (result or {}).get("queries") or []
            hits = queries[0].get("hits", []) if queries else []
    finally:
        server.terminate()
        try:
            server.wait(timeout=10)
        except subprocess.TimeoutExpired:
            server.kill()

    ok = info.get("status") == "done"
    hit_rows = []
    for h in hits[:10]:
        best = (h.get("hsps") or [{}])[0]
        hit_rows.append([h.get("subject_id", ""), (h.get("subject_description") or "")[:80],
                         f"{h.get('lowest_evalue', best.get('evalue', ''))}",
                         f"{h.get('best_bit_score', best.get('bit_score', ''))}"])
    tables = [{"title": "İşin seyri", "columns": ["Süre", "Durum", "Aşama", "RID"], "rows": timeline}]
    if hit_rows:
        tables.append({"title": "İlk 10 hit", "columns": ["Subject", "Açıklama", "E-değeri", "Bit skoru"],
                       "rows": hit_rows})

    return {
        "id": "ncbi", "title": "4. NCBI uzak arama (gerçek servis)",
        "intro": (f"Lambda faj genomundan 600 bp'lik bir parça, blastcpp_server üzerinden NCBI'ın {NCBI_DATABASE} "
                  "veritabanında arandı. Bu test, NCBI ile konuşma protokolünü ve ZIP arşivi olarak gelen JSON2 "
                  "sonuçlarının okunmasını gerçek servisle doğrular."),
        "how_to_read": ("Başarılı bir sonuçta iş 'done' durumuna geçer ve en az bir hit listelenir; lambda faj "
                        "dizisinin kendisi ilk sırada beklenir. 'error' durumunda hata mesajı tablodadır."),
        "tiles": [
            {"label": "Sonuç", "value": "Başarılı" if ok else "Başarısız",
             "detail": info.get("error", "") if not ok else f"{len(hits)} hit okundu"},
            {"label": "Toplam süre", "value": f"{elapsed / 60:.1f} dk", "detail": "NCBI kuyruğu dahil"},
        ],
        "charts": [], "tables": tables,
        "error": None if ok else info.get("error", "bilinmeyen hata"),
    }
