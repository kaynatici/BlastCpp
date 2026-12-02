"""E-value calibration.

Random queries are searched against a random database, so every hit is a
chance hit. By definition of the E-value, the average number of chance
alignments per query with E <= x should be about x. A well calibrated tool
therefore lies near the diagonal of observed versus expected.
"""

import os
import random
from typing import Dict

from . import common

THRESHOLDS = [1e-3, 1e-2, 1e-1, 1.0, 10.0]


def run(ctx) -> Dict:
    rng = random.Random(ctx.seed + 1)
    n_queries = 1000 if ctx.full else 200
    query_len = 500
    n_subjects, subject_len = (400, 5000) if ctx.full else (200, 5000)

    db_fasta = os.path.join(ctx.workdir, "calibration_db.fasta")
    common.write_fasta(db_fasta, [(f"rnd_{i:04d}", common.random_dna(rng, subject_len))
                                  for i in range(n_subjects)])
    query_fasta = os.path.join(ctx.workdir, "calibration_queries.fasta")
    common.write_fasta(query_fasta, [(f"r{i:04d}", common.random_dna(rng, query_len))
                                     for i in range(n_queries)])

    observed: Dict[str, Dict[float, float]] = {}
    for key, tool in ctx.tools.items():
        prefix = os.path.join(ctx.workdir, f"calibration_{tool.kind}")
        if not os.path.exists(prefix + (".nsq" if tool.kind == "blastn" else ".bidx")):
            tool.make_db(db_fasta, prefix)
        ctx.log(f"  {tool.label} ({n_queries} rastgele sorgu)")
        hits = common.parse_outfmt6(tool.search(prefix, query_fasta, evalue=10.0).stdout)
        observed[key] = {x: sum(1 for h in hits if h["evalue"] <= x) / n_queries for x in THRESHOLDS}

    series = []
    for key, tool in ctx.tools.items():
        points = [[x, observed[key][x], f"{tool.label}: E ≤ {x:g} için sorgu başına {observed[key][x]:.3f} hit"]
                  for x in THRESHOLDS if observed[key][x] > 0]
        series.append({"key": key, "label": tool.label, "points": points})

    rows = []
    for x in THRESHOLDS:
        rows.append([f"{x:g}", f"{x:g}"] + [f"{observed[k][x]:.3f}" + (f" (×{observed[k][x] / x:.2f})" if observed[k][x] else "")
                                           for k in ctx.tools])

    b10, c10 = observed["blastn"][10.0], observed["blastcpp"][10.0]
    return {
        "id": "calibration", "title": "2. E-değeri kalibrasyonu",
        "intro": (f"{n_queries} rastgele sorgu ({query_len} bp), {n_subjects} rastgele diziden oluşan bir veritabanında "
                  "arandı; bulunan her hit tesadüfidir. E-değerinin tanımı gereği, E ≤ x eşiğinde sorgu başına ortalama "
                  "yaklaşık x tesadüfi hit beklenir."),
        "how_to_read": ("Köşegen beklenen değerdir. Köşegenin üstündeki nokta, aracın E-değerlerini olduğundan "
                        "iyimser verdiğini (fazla yanlış pozitif), altındaki nokta ise temkinli verdiğini gösterir. "
                        "Hiç hit gözlenmeyen eşikler grafikte gösterilmez, tabloda 0 olarak yer alır."),
        "tiles": [{"label": "E ≤ 10'da sorgu başına tesadüfi hit", "value": f"{c10:.2f}",
                   "detail": f"blastcpp; BLAST+: {b10:.2f}, beklenen ≈ 10"}],
        "charts": [{
            "kind": "line", "title": "Gözlenen ve beklenen tesadüfi hit sayısı",
            "subtitle": "Sorgu başına E ≤ x olan hizalama sayısı (log-log); köşegen = beklenen",
            "x_label": "E-değeri eşiği x", "y_label": "Sorgu başına tesadüfi hit",
            "x_log": True, "y_log": True, "reference": "diagonal", "series": series,
        }],
        "tables": [{"title": "Kalibrasyon tablosu (parantez içinde gözlenen/beklenen oranı)",
                    "columns": ["Eşik x", "Beklenen"] + [t.label for t in ctx.tools.values()], "rows": rows}],
    }
