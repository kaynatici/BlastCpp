"""Shared helpers for the validation suites: running tools with time and
memory measurement, synthetic sequences with known ground truth, and
BLAST tabular (outfmt 6) parsing.

Only the Python standard library is used, so the suites run anywhere
Python 3.8+ and the two search tools are available.
"""

import os
import random
import shutil
import subprocess
import tempfile
import time
from typing import Dict, List, Optional, Sequence, Tuple

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGTacgtN", "TGCAtgcaN")


# --------------------------------------------------------------------------
# Running commands
# --------------------------------------------------------------------------

class RunResult:
    def __init__(self, returncode: int, stdout: str, stderr: str, seconds: float, peak_mb: float):
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr
        self.seconds = seconds
        self.peak_mb = peak_mb

    @property
    def ok(self) -> bool:
        return self.returncode == 0


def run_measured(cmd: Sequence[str], timeout: Optional[float] = None) -> RunResult:
    """Runs cmd and returns its output, wall-clock time and peak memory.

    Peak memory is the child's own maximum resident set size, read with
    os.wait4 so that earlier, larger runs do not affect the value.
    """
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        start = time.perf_counter()
        proc = subprocess.Popen(list(cmd), stdout=out, stderr=err)
        deadline = None if timeout is None else start + timeout
        status, rusage = 0, None
        if deadline is None:
            # A single blocking wait: no polling loop for long measurements.
            _, status, rusage = os.wait4(proc.pid, 0)
        while deadline is not None:
            pid, status, rusage = os.wait4(proc.pid, os.WNOHANG)
            if pid == proc.pid:
                break
            if time.perf_counter() > deadline:
                proc.kill()
                pid, status, rusage = os.wait4(proc.pid, 0)
                break
            time.sleep(0.005)
        seconds = time.perf_counter() - start
        proc.returncode = os.waitstatus_to_exitcode(status) if hasattr(os, "waitstatus_to_exitcode") else (status >> 8)
        out.seek(0)
        err.seek(0)
        # ru_maxrss is in kilobytes on Linux and bytes on macOS.
        divisor = 1024.0 * 1024.0 if os.uname().sysname == "Darwin" else 1024.0
        peak_mb = (rusage.ru_maxrss / divisor) if rusage else 0.0
        return RunResult(proc.returncode, out.read().decode(errors="replace"),
                         err.read().decode(errors="replace"), seconds, peak_mb)


def require_ok(result: RunResult, what: str) -> RunResult:
    if not result.ok:
        raise RuntimeError(f"{what} failed (exit {result.returncode}):\n{result.stderr.strip()[-2000:]}")
    return result


# --------------------------------------------------------------------------
# Sequences
# --------------------------------------------------------------------------

def random_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choice(BASES) for _ in range(length))


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def mutate(seq: str, rng: random.Random, substitution_rate: float, indel_rate: float) -> str:
    """Copy of seq with random substitutions and single-base indels."""
    out = []
    for base in seq:
        r = rng.random()
        if r < indel_rate / 2:
            continue  # deletion
        if r < indel_rate:
            out.append(rng.choice(BASES))  # insertion before this base
        if rng.random() < substitution_rate:
            out.append(rng.choice([b for b in BASES if b != base.upper()]))
        else:
            out.append(base)
    return "".join(out)


def write_fasta(path: str, records: Sequence[Tuple[str, str]], width: int = 70) -> None:
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def read_fasta(path: str) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(parts)))
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line)
    if name is not None:
        records.append((name, "".join(parts)))
    return records


# --------------------------------------------------------------------------
# Tabular output
# --------------------------------------------------------------------------

def parse_outfmt6(text: str) -> List[Dict]:
    hits = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 12:
            continue
        hits.append({
            "qseqid": f[0], "sseqid": f[1], "pident": float(f[2]), "length": int(f[3]),
            "qstart": int(f[6]), "qend": int(f[7]), "sstart": int(f[8]), "send": int(f[9]),
            "evalue": float(f[10]), "bitscore": float(f[11]),
        })
    return hits


def interval_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    lo1, hi1 = min(a_start, a_end), max(a_start, a_end)
    lo2, hi2 = min(b_start, b_end), max(b_start, b_end)
    return max(0, min(hi1, hi2) - max(lo1, lo2) + 1)


# --------------------------------------------------------------------------
# The tools under comparison
# --------------------------------------------------------------------------

class Tool:
    """One search configuration: BLAST+ blastn or blastcpp with given options.

    Both are run with the same scoring (reward 2, penalty -3, gap 5/2, word
    size 11, DUST on), which are blastcpp's defaults and the blastn task's.
    """

    def __init__(self, key: str, label: str, kind: str, binary: str, extra: Sequence[str] = ()):
        self.key = key
        self.label = label
        self.kind = kind  # "blastn" or "blastcpp"
        self.binary = binary
        self.extra = list(extra)

    def make_db(self, fasta: str, prefix: str, makeblastdb: str = "makeblastdb") -> RunResult:
        if self.kind == "blastn":
            cmd = [makeblastdb, "-in", fasta, "-dbtype", "nucl", "-out", prefix]
        else:
            cmd = [self.binary, "makedb", "--in", fasta, "--out", prefix, "--word-size", "11"]
        return require_ok(run_measured(cmd), f"{self.label} database build")

    def search(self, db_prefix: str, query_fasta: str, evalue: float = 10.0,
               max_target_seqs: int = 500, timeout: Optional[float] = None) -> RunResult:
        if self.kind == "blastn":
            cmd = [self.binary, "-task", "blastn", "-db", db_prefix, "-query", query_fasta,
                   "-outfmt", "6", "-evalue", repr(evalue), "-max_target_seqs", str(max_target_seqs),
                   "-word_size", "11", "-reward", "2", "-penalty", "-3",
                   "-gapopen", "5", "-gapextend", "2", "-dust", "yes", "-num_threads", "1"]
        else:
            cmd = [self.binary, "search", "--db", db_prefix, "--query", query_fasta,
                   "--outfmt", "6", "--evalue", repr(evalue), "--max-target-seqs", str(max_target_seqs),
                   "--word-size", "11", "--threads", "1"]
        return require_ok(run_measured(cmd + self.extra, timeout=timeout), f"{self.label} search")


def find_tools(build_dir: str) -> Dict[str, Tool]:
    """BLAST+ and the two blastcpp configurations (gap trigger on/off)."""
    blastn = shutil.which("blastn")
    blastcpp = os.path.join(build_dir, "blastcpp")
    missing = []
    if not blastn or not shutil.which("makeblastdb"):
        missing.append("NCBI BLAST+ (blastn, makeblastdb) not found in PATH")
    if not os.path.isfile(blastcpp):
        missing.append(f"blastcpp binary not found at {blastcpp} (build the project first)")
    if missing:
        raise SystemExit("Cannot run the validation:\n  - " + "\n  - ".join(missing))
    return {
        "blastn": Tool("blastn", "BLAST+ blastn", "blastn", blastn),
        "blastcpp": Tool("blastcpp", "blastcpp", "blastcpp", blastcpp),
        "blastcpp_notrigger": Tool("blastcpp_notrigger", "blastcpp (gap trigger kapalı)", "blastcpp",
                                   blastcpp, ["--gap-trigger", "0"]),
    }
