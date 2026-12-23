#!/usr/bin/env python3
"""Runs the blastcpp validation suites and writes results.json + report.html.

Usage (from the repository root):
    python3 validation/run_validation.py                    # quick profile (~5-15 min)
    python3 validation/run_validation.py --full             # thesis profile (longer)
    python3 validation/run_validation.py --suites sensitivity,calibration
    python3 validation/run_validation.py --ncbi-email you@example.org   # also the NCBI test

Requirements: Python 3.8+, NCBI BLAST+ (blastn, makeblastdb, blastdbcmd) on
PATH and a built blastcpp (build/blastcpp, build/blastcpp_server).
"""

import argparse
import datetime
import json
import multiprocessing
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from suites import calibration, common, ncbi_remote, performance, sensitivity  # noqa: E402
from report import render  # noqa: E402

SUITES = {
    "sensitivity": sensitivity,
    "calibration": calibration,
    "performance": performance,
    "ncbi": ncbi_remote,
}
TITLES = {
    "sensitivity": "1. Duyarlılık ve doğruluk",
    "calibration": "2. E-değeri kalibrasyonu",
    "performance": "3. Süre ve bellek",
    "ncbi": "4. NCBI uzak arama (gerçek servis)",
}


class Context:
    def __init__(self, args, repo_root, workdir, tools):
        self.seed = args.seed
        self.full = args.full
        self.workdir = workdir
        self.tools = tools
        self.repo_root = repo_root
        self.build_dir = os.path.abspath(args.build_dir)
        self.ncbi_email = args.ncbi_email
        # Monotonic clock: WSL can step the wall clock backwards mid-run.
        self.started = time.monotonic()

    def log(self, msg: str) -> None:
        print(f"[{time.monotonic() - self.started:7.1f} s] {msg}", flush=True)


def _cmd_output(cmd, cwd=None) -> str:
    try:
        return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=30).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def _cpu_model() -> str:
    try:
        with open("/proc/cpuinfo") as fh:
            for line in fh:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return _cmd_output(["sysctl", "-n", "machdep.cpu.brand_string"]) or platform.processor() or "?"


def _environment(repo_root: str, args) -> dict:
    commit = _cmd_output(["git", "rev-parse", "--short", "HEAD"], cwd=repo_root)
    dirty = _cmd_output(["git", "status", "--porcelain", "--untracked-files=no"], cwd=repo_root)
    return {
        "blastcpp commit": commit + (" (kaydedilmemiş değişiklik var)" if dirty else ""),
        "BLAST+ sürümü": _cmd_output(["blastn", "-version"]).splitlines()[0] if shutil.which("blastn") else "?",
        "İşlemci": _cpu_model(),
        "Çekirdek sayısı": str(os.cpu_count()),
        "İşletim sistemi": f"{platform.system()} {platform.release()}",
        "Python": platform.python_version(),
        "Profil": "tam (--full)" if args.full else "hızlı",
        "Rastgele tohum (seed)": str(args.seed),
    }


def _error_section(name: str, message: str) -> dict:
    return {"id": name, "title": TITLES[name], "intro": "Bu test bir hatayla durdu.",
            "error": message, "tiles": [], "charts": [], "tables": []}


def _suite_child(name: str, ctx: Context, conn) -> None:
    """Runs one suite in a forked child and sends its section back."""
    try:
        section = SUITES[name].run(ctx)
    except Exception as exc:  # reported to the parent as an error section
        traceback.print_exc()
        section = _error_section(name, f"{type(exc).__name__}: {exc}")
    conn.send(section)
    conn.close()


def _run_suite_isolated(name: str, ctx: Context) -> dict:
    """Runs a suite in its own process so that a crash of the Python
    interpreter itself (e.g. a segmentation fault) loses only that suite."""
    if "fork" not in multiprocessing.get_all_start_methods():
        try:
            return SUITES[name].run(ctx)
        except Exception as exc:
            traceback.print_exc()
            return _error_section(name, f"{type(exc).__name__}: {exc}")
    mp = multiprocessing.get_context("fork")
    parent_conn, child_conn = mp.Pipe(duplex=False)
    proc = mp.Process(target=_suite_child, args=(name, ctx, child_conn))
    proc.start()
    child_conn.close()
    section = None
    try:
        section = parent_conn.recv()
    except EOFError:
        pass  # the child died before sending anything
    proc.join()
    if section is not None:
        return section
    code = proc.exitcode
    if code is not None and code < 0:
        reason = f"Python süreci {-code} numaralı sinyalle çöktü"
        if -code == 11:
            reason += " (segmentation fault)"
    else:
        reason = f"Python süreci beklenmedik biçimde sonlandı (çıkış kodu {code})"
    print(reason, file=sys.stderr, flush=True)
    return _error_section(name, reason + ". Diğer testler etkilenmedi; bu test tekrar çalıştırılabilir.")


def _write_outputs(out_dir: str, results: dict) -> None:
    """Writes results.json and report.html atomically (temp file + rename)."""
    for fname, text in (("results.json", json.dumps(results, ensure_ascii=False, indent=1)),
                        ("report.html", render.render_report(results))):
        path = os.path.join(out_dir, fname)
        with open(path + ".tmp", "w", encoding="utf-8") as fh:
            fh.write(text)
        os.replace(path + ".tmp", path)


def main() -> int:
    repo_root = os.path.dirname(HERE)
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--build-dir", default=os.path.join(repo_root, "build"),
                        help="blastcpp derleme klasörü (varsayılan: <repo>/build)")
    parser.add_argument("--full", action="store_true", help="daha çok sorgu ve daha uzun ölçümler (tez profili)")
    parser.add_argument("--suites", default="sensitivity,calibration,performance,ncbi",
                        help="virgülle ayrılmış test listesi: " + ",".join(SUITES))
    parser.add_argument("--ncbi-email", default=None,
                        help="NCBI testi için iletişim e-postası; verilmezse NCBI testi atlanır")
    parser.add_argument("--seed", type=int, default=20261202, help="rastgele tohum (aynı tohum = aynı veri)")
    parser.add_argument("--out", default=os.path.join(HERE, "results"), help="sonuç klasörü")
    parser.add_argument("--keep-workdir", action="store_true", help="geçici veritabanı/sorgu dosyalarını silme")
    args = parser.parse_args()

    selected = [s.strip() for s in args.suites.split(",") if s.strip()]
    unknown = [s for s in selected if s not in SUITES]
    if unknown:
        parser.error("bilinmeyen test: " + ", ".join(unknown))

    tools = common.find_tools(os.path.abspath(args.build_dir))
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    out_dir = os.path.join(args.out, stamp)
    os.makedirs(out_dir, exist_ok=True)
    workdir = tempfile.mkdtemp(prefix="blastcpp-validation-")
    ctx = Context(args, repo_root, workdir, tools)

    results = {
        "generated": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
        "mode": "tam profil" if args.full else "hızlı profil",
        "environment": _environment(repo_root, args),
        "sections": [],
    }
    sections = results["sections"]
    try:
        for name in selected:
            ctx.log(f"{TITLES[name]} başlıyor")
            t0 = time.monotonic()
            section = _run_suite_isolated(name, ctx)
            section["duration_seconds"] = round(time.monotonic() - t0, 1)
            sections.append(section)
            # Save after every suite so that nothing finished is ever lost.
            results["generated"] = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
            _write_outputs(out_dir, results)
            ctx.log(f"{TITLES[name]} bitti ({section['duration_seconds']} s), sonuçlar kaydedildi")
    finally:
        if args.keep_workdir:
            print(f"Geçici dosyalar: {workdir}")
        else:
            shutil.rmtree(workdir, ignore_errors=True)

    print()
    print(f"Rapor : {os.path.join(out_dir, 'report.html')}")
    print(f"Veri  : {os.path.join(out_dir, 'results.json')}")
    failed = [s["title"] for s in sections if s.get("error")]
    if failed:
        print("Hata veren testler: " + ", ".join(failed))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
