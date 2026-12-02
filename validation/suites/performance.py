"""Runtime and peak memory.

Queries of increasing length are cut from the database (90 % identity, so
they resemble real homologs) and searched with each tool. Wall-clock time
and peak resident memory of each run are measured. Database construction
is measured as well. Uses the E. coli genome when available, otherwise a
random database of the same size.
"""

import os
import random
import statistics
from typing import Dict, List

from . import common
from .sensitivity import _ecoli_fasta

# blastcpp with the gap trigger disabled reproduces the old behaviour, whose
# run time grows roughly quadratically; very long queries are skipped for it.
NO_TRIGGER_MAX_LEN = {False: 20_000, True: 100_000}


def _dir_size_mb(prefix: str) -> float:
    folder, base = os.path.dirname(prefix), os.path.basename(prefix)
    total = sum(os.path.getsize(os.path.join(folder, f)) for f in os.listdir(folder) if f.startswith(base + "."))
    return total / (1024.0 * 1024.0)


def run(ctx) -> Dict:
    rng = random.Random(ctx.seed + 2)
    lengths = [1_000, 5_000, 20_000, 100_000] + ([400_000] if ctx.full else [])
    repeats = 3 if ctx.full else 1

    db_fasta = _ecoli_fasta(ctx.repo_root, ctx.workdir)
    db_label = "E. coli K-12 MG1655 genomu (4,6 Mb)"
    if db_fasta is None:
        db_fasta = os.path.join(ctx.workdir, "perf_db.fasta")
        common.write_fasta(db_fasta, [("random_genome", common.random_dna(rng, 4_600_000))])
        db_label = "Rastgele 4,6 Mb dizi (E. coli bulunamadı)"
    genome = common.read_fasta(db_fasta)[0][1]

    # Database construction
    build_rows, prefixes = [], {}
    for kind, tool in (("blastn", ctx.tools["blastn"]), ("blastcpp", ctx.tools["blastcpp"])):
        prefix = os.path.join(ctx.workdir, f"perf_{kind}")
        ctx.log(f"  veritabanı: {tool.label}")
        built = tool.make_db(db_fasta, prefix)
        prefixes[kind] = prefix
        build_rows.append([tool.label.replace(" (gap trigger kapalı)", ""), f"{built.seconds:.2f} s",
                           f"{built.peak_mb:.0f} MB", f"{_dir_size_mb(prefix):.1f} MB"])

    measurements: Dict[str, Dict[int, Dict[str, float]]] = {k: {} for k in ctx.tools}
    for length in lengths:
        start = rng.randrange(0, len(genome) - length)
        query = common.mutate(genome[start:start + length], rng, 0.09, 0.01)
        query_fasta = os.path.join(ctx.workdir, f"perf_query_{length}.fasta")
        common.write_fasta(query_fasta, [(f"perf_{length}", query)])
        for key, tool in ctx.tools.items():
            if key == "blastcpp_notrigger" and length > NO_TRIGGER_MAX_LEN[ctx.full]:
                continue
            ctx.log(f"  {length:,} bp: {tool.label}")
            runs = [tool.search(prefixes[tool.kind], query_fasta) for _ in range(repeats)]
            measurements[key][length] = {
                "seconds": statistics.median(r.seconds for r in runs),
                "peak_mb": statistics.median(r.peak_mb for r in runs),
                "hits": len(common.parse_outfmt6(runs[0].stdout)),
            }

    def series(metric: str, unit: str) -> List[Dict]:
        out = []
        for key, tool in ctx.tools.items():
            pts = [[L, m[metric], f"{tool.label}: {L:,} bp → {m[metric]:.2f} {unit}"]
                   for L, m in sorted(measurements[key].items())]
            out.append({"key": key, "label": tool.label, "points": pts})
        return out

    rows = []
    for L in lengths:
        row = [f"{L:,} bp"]
        for key in ctx.tools:
            m = measurements[key].get(L)
            row.append(f"{m['seconds']:.2f} s · {m['peak_mb']:.0f} MB · {m['hits']} hit" if m else "atlandı")
        rows.append(row)

    longest = max(L for L in lengths if L in measurements["blastcpp"] and L in measurements["blastn"])
    ratio = measurements["blastcpp"][longest]["seconds"] / max(measurements["blastn"][longest]["seconds"], 1e-9)
    tiles = [{"label": f"{longest:,} bp sorguda süre", "value": f"{measurements['blastcpp'][longest]['seconds']:.1f} s",
              "detail": f"blastcpp; BLAST+: {measurements['blastn'][longest]['seconds']:.1f} s (×{ratio:.1f})"}]
    common_lengths = [L for L in measurements["blastcpp_notrigger"] if L in measurements["blastcpp"]]
    if common_lengths:
        L = max(common_lengths)
        speedup = measurements["blastcpp_notrigger"][L]["seconds"] / max(measurements["blastcpp"][L]["seconds"], 1e-9)
        tiles.append({"label": f"Gap trigger'ın hızlandırması ({L:,} bp)", "value": f"×{speedup:.1f}",
                      "detail": f"{measurements['blastcpp_notrigger'][L]['seconds']:.1f} s → {measurements['blastcpp'][L]['seconds']:.1f} s"})

    return {
        "id": "performance", "title": "3. Süre ve bellek",
        "intro": (f"Veritabanı: {db_label}. Farklı uzunlukta sorgular genomdan alınıp %90 benzerliğe değiştirildi "
                  f"ve her araçla arandı (tek iş parçacığı, her ölçüm {repeats} çalıştırmanın medyanı). Tepe bellek, "
                  "işletim sisteminin süreç başına bildirdiği en yüksek bellek kullanımıdır."),
        "how_to_read": ("Grafikler logaritmik ölçeklidir: düz bir çizgi, sürenin sorgu uzunluğuyla orantılı arttığını "
                        "gösterir; daha dik bir çizgi daha hızlı büyüme demektir. 'Gap trigger kapalı' yapılandırma "
                        f"{NO_TRIGGER_MAX_LEN[ctx.full]:,} bp'den uzun sorgularda çok uzun sürdüğü için atlanır."),
        "tiles": tiles,
        "charts": [
            {"kind": "line", "title": "Arama süresi", "subtitle": "Saniye, sorgu uzunluğuna göre (log-log)",
             "x_label": "Sorgu uzunluğu (bp)", "y_label": "Süre (s)", "x_log": True, "y_log": True,
             "series": series("seconds", "s")},
            {"kind": "line", "title": "Tepe bellek", "subtitle": "MB, sorgu uzunluğuna göre (x ekseni log)",
             "x_label": "Sorgu uzunluğu (bp)", "y_label": "Tepe bellek (MB)", "x_log": True, "y_min": 0,
             "series": series("peak_mb", "MB")},
        ],
        "tables": [
            {"title": "Arama ölçümleri", "columns": ["Sorgu"] + [t.label for t in ctx.tools.values()], "rows": rows},
            {"title": "Veritabanı oluşturma", "columns": ["Araç", "Süre", "Tepe bellek", "Disk boyutu"],
             "rows": build_rows},
        ],
    }
