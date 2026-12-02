"""Sensitivity and accuracy against a known ground truth.

A fragment is cut from a database sequence, mutated to a chosen identity
(substitutions plus small insertions/deletions) and used as a query, on a
random strand. Because the true origin is known, each tool can be scored
exactly: was the planted region found with a significant E-value?

Runs on a synthetic random database and, when available, on the real
E. coli K-12 MG1655 genome shipped in data/ (extracted with blastdbcmd).
"""

import math
import os
import random
import shutil
import statistics
from typing import Dict, List, Optional, Tuple

from . import common

SIGNIFICANT_EVALUE = 1e-3
IDENTITIES = [100, 95, 90, 85, 80, 75, 70, 65, 60]


def _divergence_rates(identity: int) -> Tuple[float, float]:
    divergence = (100 - identity) / 100.0
    return divergence * 0.9, divergence * 0.1  # substitutions, indels


def _plant_queries(subjects: List[Tuple[str, str]], rng: random.Random, per_level: int,
                   query_len: int) -> Tuple[List[Tuple[str, str]], Dict[str, Dict]]:
    queries, truth = [], {}
    for identity in IDENTITIES:
        sub_rate, indel_rate = _divergence_rates(identity)
        for i in range(per_level):
            name, seq = rng.choice([s for s in subjects if len(s[1]) > query_len])
            start = rng.randrange(0, len(seq) - query_len)
            fragment = common.mutate(seq[start:start + query_len], rng, sub_rate, indel_rate)
            minus = rng.random() < 0.5
            if minus:
                fragment = common.reverse_complement(fragment)
            qid = f"id{identity}_q{i:03d}"
            queries.append((qid, fragment))
            truth[qid] = {"identity": identity, "subject": name,
                          "sstart": start + 1, "send": start + query_len, "minus": minus}
    return queries, truth


def _evaluate(hits: List[Dict], truth: Dict[str, Dict], query_len: int) -> Dict:
    by_query: Dict[str, List[Dict]] = {}
    for h in hits:
        by_query.setdefault(h["qseqid"], []).append(h)

    detected: Dict[str, Optional[float]] = {}
    off_target = 0
    for qid, t in truth.items():
        best = None
        for h in by_query.get(qid, []):
            if h["evalue"] > SIGNIFICANT_EVALUE:
                continue
            on_target = (h["sseqid"] == t["subject"] and
                         common.interval_overlap(h["sstart"], h["send"], t["sstart"], t["send"]) >= query_len // 2)
            if on_target:
                best = h["bitscore"] if best is None else max(best, h["bitscore"])
            else:
                off_target += 1
        detected[qid] = best

    per_level = {}
    for identity in IDENTITIES:
        ids = [q for q, t in truth.items() if t["identity"] == identity]
        found = sum(1 for q in ids if detected[q] is not None)
        per_level[identity] = {"found": found, "total": len(ids)}
    return {"detected": detected, "per_level": per_level, "off_target": off_target}


def _ecoli_fasta(repo_root: str, workdir: str) -> Optional[str]:
    db = os.path.join(repo_root, "data", "ecoli_mg1655")
    if not shutil.which("blastdbcmd") or not os.path.exists(db + ".nsq"):
        return None
    result = common.run_measured(["blastdbcmd", "-db", db, "-entry", "all"])
    if not result.ok or not result.stdout.startswith(">"):
        return None
    path = os.path.join(workdir, "ecoli.fasta")
    seq = "".join(line.strip() for line in result.stdout.splitlines()[1:])
    common.write_fasta(path, [("ecoli_mg1655", seq)])
    return path


def _run_dataset(name: str, label: str, db_fasta: str, tools: Dict[str, common.Tool], workdir: str,
                 rng: random.Random, per_level: int, query_len: int, log) -> Dict:
    subjects = common.read_fasta(db_fasta)
    queries, truth = _plant_queries(subjects, rng, per_level, query_len)
    query_fasta = os.path.join(workdir, f"{name}_queries.fasta")
    common.write_fasta(query_fasta, queries)

    results = {}
    for key, tool in tools.items():
        prefix = os.path.join(workdir, f"{name}_{tool.kind}")
        if not os.path.exists(prefix + (".nsq" if tool.kind == "blastn" else ".bidx")):
            tool.make_db(db_fasta, prefix)
        log(f"  {label}: {tool.label} ({len(queries)} sorgu)")
        run = tool.search(prefix, query_fasta)
        evaluation = _evaluate(common.parse_outfmt6(run.stdout), truth, query_len)
        evaluation["seconds"] = run.seconds
        results[key] = evaluation
    return {"label": label, "queries": len(queries), "results": results}


def run(ctx) -> Dict:
    rng = random.Random(ctx.seed)
    tools = ctx.tools
    per_level = 50 if ctx.full else 15
    query_len = 500 if ctx.full else 400

    datasets = []
    synthetic_fasta = os.path.join(ctx.workdir, "synthetic_db.fasta")
    n_subjects, subject_len = (400, 5000) if ctx.full else (100, 5000)
    common.write_fasta(synthetic_fasta, [(f"subj_{i:04d}", common.random_dna(rng, subject_len))
                                         for i in range(n_subjects)])
    datasets.append(_run_dataset("synthetic", f"Sentetik veritabanı ({n_subjects} × {subject_len // 1000} kb)",
                                 synthetic_fasta, tools, ctx.workdir, rng, per_level, query_len, ctx.log))

    ecoli = _ecoli_fasta(ctx.repo_root, ctx.workdir)
    if ecoli:
        datasets.append(_run_dataset("ecoli", "E. coli K-12 MG1655 genomu (4,6 Mb)",
                                     ecoli, tools, ctx.workdir, rng, per_level, query_len, ctx.log))

    return _section(datasets, tools, per_level, query_len)


# --------------------------------------------------------------------------
# Report section
# --------------------------------------------------------------------------

def _rate(level: Dict) -> float:
    return 100.0 * level["found"] / level["total"] if level["total"] else 0.0


def _section(datasets: List[Dict], tools, per_level: int, query_len: int) -> Dict:
    charts, tables, tiles = [], [], []
    for ds in datasets:
        series = []
        for key, tool in tools.items():
            per = ds["results"][key]["per_level"]
            series.append({"key": key, "label": tool.label, "points": [
                [identity, _rate(per[identity]),
                 f"{tool.label}: %{identity} benzerlikte {per[identity]['found']}/{per[identity]['total']} bulundu"]
                for identity in IDENTITIES]})
        charts.append({
            "kind": "line", "title": f"Duyarlılık — {ds['label']}",
            "subtitle": f"Bilinen bölgesi bulunan sorguların yüzdesi (E ≤ 10⁻³), her seviyede {per_level} sorgu, {query_len} bp",
            "x_label": "Sorgunun kaynağa benzerliği (%)", "y_label": "Bulunan (%)",
            "x_reversed": True, "y_min": 0, "y_max": 100, "series": series,
        })
        rows = []
        for identity in IDENTITIES:
            rows.append([f"%{identity}"] + [
                f"{ds['results'][k]['per_level'][identity]['found']}/{ds['results'][k]['per_level'][identity]['total']}"
                f" ({_rate(ds['results'][k]['per_level'][identity]):.0f}%)" for k in tools])
        rows.append(["Planlanan bölge dışında anlamlı hit"] + [str(ds["results"][k]["off_target"]) for k in tools])
        rows.append(["Arama süresi"] + [f"{ds['results'][k]['seconds']:.2f} s" for k in tools])
        tables.append({"title": f"Duyarlılık tablosu — {ds['label']}",
                       "columns": ["Benzerlik"] + [t.label for t in tools.values()], "rows": rows})

    # Bit-score agreement where both tools found the planted region.
    points, diffs, pairs_x, pairs_y = [], [], [], []
    for ds in datasets:
        a = ds["results"]["blastn"]["detected"]
        b = ds["results"]["blastcpp"]["detected"]
        for qid in a:
            if a[qid] is not None and b[qid] is not None:
                points.append([a[qid], b[qid], f"{qid}: BLAST+ {a[qid]:.1f} bit, blastcpp {b[qid]:.1f} bit"])
                diffs.append(b[qid] - a[qid])
                pairs_x.append(a[qid])
                pairs_y.append(b[qid])
    if points:
        corr = _pearson(pairs_x, pairs_y)
        charts.append({
            "kind": "scatter", "title": "Bit skoru uyumu",
            "subtitle": "İki aracın da bulduğu bölgeler için en iyi hizalamanın bit skoru; çapraz çizgi tam eşitlik",
            "x_label": "BLAST+ bit skoru", "y_label": "blastcpp bit skoru", "reference": "diagonal",
            "series": [{"key": "blastcpp", "label": "Sorgu", "points": points}],
        })
        tables.append({"title": "Bit skoru uyumu", "columns": ["Ölçü", "Değer"], "rows": [
            ["Karşılaştırılan sorgu", str(len(points))],
            ["Pearson korelasyonu", f"{corr:.4f}"],
            ["Ortalama fark (blastcpp − BLAST+)", f"{statistics.mean(diffs):+.2f} bit"],
            ["Medyan mutlak fark", f"{statistics.median(abs(d) for d in diffs):.2f} bit"],
        ]})
        tiles.append({"label": "Bit skoru korelasyonu", "value": f"{corr:.3f}",
                      "detail": f"{len(points)} ortak bulunan bölge"})

    hardest = IDENTITIES[-1]
    for ds in datasets:
        level = {k: ds["results"][k]["per_level"][hardest] for k in ("blastn", "blastcpp")}
        tiles.append({"label": f"%{hardest} benzerlikte duyarlılık — {ds['label'].split(' (')[0]}",
                      "value": f"{_rate(level['blastcpp']):.0f}%",
                      "detail": f"BLAST+: {_rate(level['blastn']):.0f}%"})

    return {
        "id": "sensitivity", "title": "1. Duyarlılık ve doğruluk",
        "intro": ("Veritabanından alınan parçalar bilinen oranlarda değiştirilip (yerine koyma ve küçük "
                  "ekleme/silmeler) rastgele iplikte sorgu olarak arandı. Gerçek kaynak bilindiği için her aracın "
                  "o bölgeyi E ≤ 10⁻³ ile bulup bulmadığı kesin olarak sayılabiliyor."),
        "how_to_read": ("Çizgiler sağa doğru (benzerlik azaldıkça) düşer. blastcpp çizgisinin BLAST+'a yakın olması "
                        "istenir. 'Gap trigger kapalı' çizgisi, eşiğin duyarlılığa etkisini gösterir. Gerçek genomda "
                        "planlanan bölge dışındaki anlamlı hitler, genomdaki tekrar bölgelerinden de gelebilir."),
        "tiles": tiles, "charts": charts, "tables": tables,
    }


def _pearson(xs: List[float], ys: List[float]) -> float:
    if len(xs) < 2:
        return float("nan")
    mx, my = statistics.mean(xs), statistics.mean(ys)
    sx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(sum((y - my) ** 2 for y in ys))
    if sx == 0 or sy == 0:
        return float("nan")
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (sx * sy)
