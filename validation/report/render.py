"""Renders validation results as one self-contained HTML file.

Charts are inline SVG with hover tooltips and a data table under each
chart; there are no external scripts, fonts or network requests, so the
report opens offline in any browser. Colours follow the validated default
palette of the data-viz guidelines: each tool keeps the same categorical
colour in every chart, with separate light and dark steps.
"""

import html
import math
from typing import Dict, List, Optional, Sequence, Tuple

# Fixed categorical slot per tool (colour follows the entity, never its rank).
SERIES_SLOT = {"blastn": 1, "blastcpp": 2, "blastcpp_notrigger": 3}

CSS = """
.viz-root {
  color-scheme: light;
  --surface-0: #f6f6f4; --surface-1: #ffffff; --border: #e3e3e0;
  --text-primary: #191919; --text-secondary: #666666; --grid: #ececea; --axis: #b9b9b5;
  --series-1: #257de0; --series-2: #f47230; --series-3: #00b894; --reference: #9a9a96;
}
@media (prefers-color-scheme: dark) {
  :root:where(:not([data-theme="light"])) .viz-root {
    color-scheme: dark;
    --surface-0: #111111; --surface-1: #191919; --border: #2e2e2e;
    --text-primary: #efefef; --text-secondary: #9c9c9c; --grid: #262626; --axis: #4a4a4a;
    --series-1: #338ced; --series-2: #e76624; --series-3: #00a888; --reference: #6f6f6f;
  }
}
:root[data-theme="dark"] .viz-root {
  color-scheme: dark;
  --surface-0: #111111; --surface-1: #191919; --border: #2e2e2e;
  --text-primary: #efefef; --text-secondary: #9c9c9c; --grid: #262626; --axis: #4a4a4a;
  --series-1: #338ced; --series-2: #e76624; --series-3: #00a888; --reference: #6f6f6f;
}
* { box-sizing: border-box; }
body { margin: 0; background: var(--surface-0); color: var(--text-primary);
       font: 15px/1.55 system-ui, -apple-system, "Segoe UI", Roboto, sans-serif; }
.viz-root { background: var(--surface-0); color: var(--text-primary); min-height: 100vh; }
main { max-width: 1080px; margin: 0 auto; padding: 32px 16px 64px; }
h1 { font-size: 28px; margin: 0 0 4px; }
h2 { font-size: 21px; margin: 48px 0 8px; padding-top: 16px; border-top: 1px solid var(--border); }
h3 { font-size: 16px; margin: 0 0 2px; }
p { margin: 6px 0; }
.muted { color: var(--text-secondary); }
.howto { background: var(--surface-1); border: 1px solid var(--border); border-radius: 8px; padding: 10px 14px; margin: 12px 0; }
.howto b { font-weight: 600; }
.tiles { display: grid; grid-template-columns: repeat(auto-fill, minmax(220px, 1fr)); gap: 12px; margin: 16px 0; }
.tile { background: var(--surface-1); border: 1px solid var(--border); border-radius: 10px; padding: 12px 14px; }
.tile .label { color: var(--text-secondary); font-size: 13px; }
.tile .value { font-size: 28px; font-weight: 650; font-variant-numeric: tabular-nums; margin: 2px 0; }
.tile .detail { color: var(--text-secondary); font-size: 13px; }
.card { background: var(--surface-1); border: 1px solid var(--border); border-radius: 10px; padding: 16px; margin: 16px 0; }
.chart { position: relative; overflow-x: auto; }
.chart svg { min-width: 600px; }
.chart svg { width: 100%; height: auto; display: block; overflow: visible; }
.legend { display: flex; flex-wrap: wrap; gap: 6px 18px; margin: 8px 0 4px; font-size: 13px; color: var(--text-secondary); }
.legend span { display: inline-flex; align-items: center; gap: 6px; }
.swatch { width: 14px; height: 3px; border-radius: 2px; display: inline-block; }
.tick { font-size: 12px; fill: var(--text-secondary); font-variant-numeric: tabular-nums; }
.axis-title { font-size: 12.5px; fill: var(--text-secondary); }
.gridline { stroke: var(--grid); stroke-width: 1; }
.axisline { stroke: var(--axis); stroke-width: 1; }
.endlabel { font-size: 12px; fill: var(--text-primary); }
.ref { stroke: var(--reference); stroke-width: 1.5; stroke-dasharray: 5 4; fill: none; }
.series-line { fill: none; stroke-width: 2; stroke-linejoin: round; stroke-linecap: round; }
.dot { stroke: var(--surface-1); stroke-width: 2; }
.hit { fill: transparent; cursor: default; }
.hit:hover + .dot, .dot.active { r: 6; }
.tooltip { position: absolute; pointer-events: none; background: var(--surface-1); color: var(--text-primary);
           border: 1px solid var(--border); border-radius: 6px; padding: 6px 9px; font-size: 13px;
           box-shadow: 0 4px 14px rgba(0,0,0,.12); white-space: nowrap; display: none; z-index: 2; }
details { margin-top: 8px; }
summary { cursor: pointer; color: var(--text-secondary); font-size: 13px; }
table { border-collapse: collapse; width: 100%; font-size: 13.5px; font-variant-numeric: tabular-nums; }
th, td { text-align: left; padding: 6px 10px; border-bottom: 1px solid var(--border); vertical-align: top; }
th { color: var(--text-secondary); font-weight: 600; }
.table-wrap { overflow-x: auto; }
.env td:first-child { color: var(--text-secondary); width: 220px; }
.skipped { border-left: 3px solid var(--axis); padding-left: 12px; }
.error { border-left: 3px solid #d03b3b; padding-left: 12px; }
nav a { color: inherit; margin-right: 14px; font-size: 14px; }

.scrollhint { display: none; font-size: 12px; }
@media (max-width: 640px) { .scrollhint { display: block; } .tile .value { font-size: 24px; } h1 { font-size: 23px; } }
"""

SCRIPT = """
document.querySelectorAll('.chart').forEach(function (chart) {
  var tip = chart.querySelector('.tooltip');
  chart.querySelectorAll('.hit').forEach(function (hit) {
    var dot = hit.nextElementSibling;
    function show(ev) {
      tip.textContent = hit.getAttribute('data-tip');
      tip.style.display = 'block';
      var box = chart.getBoundingClientRect();
      var x = ev.clientX - box.left + 12, y = ev.clientY - box.top - 34;
      if (x + tip.offsetWidth > box.width) { x = ev.clientX - box.left - tip.offsetWidth - 12; }
      tip.style.left = Math.max(0, x) + 'px';
      tip.style.top = Math.max(0, y) + 'px';
      if (dot) { dot.classList.add('active'); }
    }
    function hide() { tip.style.display = 'none'; if (dot) { dot.classList.remove('active'); } }
    hit.addEventListener('mousemove', show);
    hit.addEventListener('mouseleave', hide);
    hit.addEventListener('focus', function (ev) {
      var r = hit.getBoundingClientRect(); show({clientX: r.left + r.width / 2, clientY: r.top});
    });
    hit.addEventListener('blur', hide);
  });
});
"""

W, H = 1000, 400
M_LEFT, M_RIGHT, M_TOP, M_BOTTOM = 64, 230, 16, 52


def esc(text) -> str:
    return html.escape(str(text), quote=True)


# --------------------------------------------------------------------------
# Scales and ticks
# --------------------------------------------------------------------------

def _nice_step(span: float, target: int = 5) -> float:
    raw = span / max(target, 1)
    mag = 10 ** math.floor(math.log10(raw)) if raw > 0 else 1
    for m in (1, 2, 2.5, 5, 10):
        if raw <= m * mag:
            return m * mag
    return 10 * mag


def _linear_ticks(lo: float, hi: float) -> Tuple[float, float, List[float]]:
    if hi <= lo:
        hi = lo + 1
    step = _nice_step(hi - lo)
    start = math.floor(lo / step) * step
    end = math.ceil(hi / step) * step
    ticks, v = [], start
    while v <= end + step * 1e-9:
        ticks.append(round(v, 10))
        v += step
    return start, end, ticks


def _log_ticks(lo: float, hi: float) -> Tuple[float, float, List[float]]:
    lo_e, hi_e = math.floor(math.log10(lo)), math.ceil(math.log10(hi))
    if hi_e == lo_e:
        hi_e += 1
    return 10.0 ** lo_e, 10.0 ** hi_e, [10.0 ** e for e in range(lo_e, hi_e + 1)]


def _fmt(v: float) -> str:
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1e6:
        return f"{v / 1e6:g}M"
    if a >= 1e4:
        return f"{v / 1e3:g}k"
    if a >= 1:
        return f"{v:g}"
    if a >= 1e-2:
        return f"{v:g}"
    return f"10^{int(round(math.log10(a)))}" if abs(math.log10(a) - round(math.log10(a))) < 1e-9 else f"{v:.0e}"


class Axis:
    def __init__(self, values: Sequence[float], log: bool, length: float, reversed_: bool = False,
                 lo: Optional[float] = None, hi: Optional[float] = None, include: Sequence[float] = ()):
        vals = [v for v in list(values) + list(include) if v is not None and (v > 0 or not log)]
        if not vals:
            vals = [1.0]
        vmin = min(vals) if lo is None else lo
        vmax = max(vals) if hi is None else hi
        self.log = log
        if log:
            self.lo, self.hi, self.ticks = _log_ticks(max(vmin, 1e-12), max(vmax, vmin * 10))
        else:
            self.lo, self.hi, self.ticks = _linear_ticks(vmin, vmax)
            if lo is not None:
                self.lo = lo
            if hi is not None:
                self.hi = hi
            self.ticks = [t for t in self.ticks if self.lo - 1e-9 <= t <= self.hi + 1e-9]
        self.length = length
        self.reversed = reversed_

    def __call__(self, v: float) -> float:
        if self.log:
            f = (math.log10(v) - math.log10(self.lo)) / (math.log10(self.hi) - math.log10(self.lo))
        else:
            f = (v - self.lo) / (self.hi - self.lo)
        return (1 - f if self.reversed else f) * self.length


# --------------------------------------------------------------------------
# Charts
# --------------------------------------------------------------------------

def _series_color(key: str, index: int) -> str:
    return f"var(--series-{SERIES_SLOT.get(key, index + 1)})"


def render_chart(chart: Dict, chart_id: str) -> str:
    series = [s for s in chart["series"] if s["points"]]
    plot_w, plot_h = W - M_LEFT - M_RIGHT, H - M_TOP - M_BOTTOM
    xs = [p[0] for s in series for p in s["points"]]
    ys = [p[1] for s in series for p in s["points"]]
    diagonal = chart.get("reference") == "diagonal"
    if diagonal and xs:
        both = xs + ys
        lo, hi = min(v for v in both if not chart.get("x_log") or v > 0), max(both)
        x_axis = Axis(both, chart.get("x_log", False), plot_w, lo=None if chart.get("x_log") else lo, hi=None if chart.get("x_log") else hi)
        y_axis = Axis(both, chart.get("y_log", False), plot_h, reversed_=True,
                      lo=None if chart.get("y_log") else lo, hi=None if chart.get("y_log") else hi)
    else:
        x_axis = Axis(xs, chart.get("x_log", False), plot_w, reversed_=chart.get("x_reversed", False))
        y_axis = Axis(ys, chart.get("y_log", False), plot_h, reversed_=True,
                      lo=chart.get("y_min"), hi=chart.get("y_max"))

    out = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-labelledby="{chart_id}-title">',
           f'<g transform="translate({M_LEFT},{M_TOP})">']
    for t in y_axis.ticks:
        y = y_axis(t)
        out.append(f'<line class="gridline" x1="0" x2="{plot_w}" y1="{y:.1f}" y2="{y:.1f}"/>')
        out.append(f'<text class="tick" x="-8" y="{y + 4:.1f}" text-anchor="end">{esc(_fmt(t))}</text>')
    for t in x_axis.ticks:
        x = x_axis(t)
        out.append(f'<line class="axisline" x1="{x:.1f}" x2="{x:.1f}" y1="{plot_h}" y2="{plot_h + 5}"/>')
        out.append(f'<text class="tick" x="{x:.1f}" y="{plot_h + 19}" text-anchor="middle">{esc(_fmt(t))}</text>')
    out.append(f'<line class="axisline" x1="0" x2="{plot_w}" y1="{plot_h}" y2="{plot_h}"/>')
    out.append(f'<text class="axis-title" x="{plot_w / 2:.1f}" y="{plot_h + 42}" text-anchor="middle">{esc(chart["x_label"])}</text>')
    out.append(f'<text class="axis-title" transform="translate({-48},{plot_h / 2:.1f}) rotate(-90)" text-anchor="middle">{esc(chart["y_label"])}</text>')

    if diagonal:
        lo = max(x_axis.lo, y_axis.lo)
        hi = min(x_axis.hi, y_axis.hi)
        out.append(f'<line class="ref" x1="{x_axis(lo):.1f}" y1="{y_axis(lo):.1f}" x2="{x_axis(hi):.1f}" y2="{y_axis(hi):.1f}"/>')

    end_labels = []
    for i, s in enumerate(series):
        color = _series_color(s["key"], i)
        pts = sorted(s["points"], key=lambda p: p[0])
        if chart["kind"] == "line" and len(pts) > 1:
            path = " ".join(f"{'M' if j == 0 else 'L'}{x_axis(p[0]):.1f},{y_axis(p[1]):.1f}" for j, p in enumerate(pts))
            out.append(f'<path class="series-line" d="{path}" stroke="{color}"/>')
            last = max(pts, key=lambda p: x_axis(p[0]))
            end_labels.append([x_axis(last[0]), y_axis(last[1]), s["label"], color])
        radius = 4.5 if chart["kind"] == "scatter" else 4.5
        for p in pts:
            cx, cy = x_axis(p[0]), y_axis(p[1])
            tip = p[2] if len(p) > 2 else f"{s['label']}: {_fmt(p[0])}, {_fmt(p[1])}"
            out.append(f'<circle class="hit" cx="{cx:.1f}" cy="{cy:.1f}" r="11" tabindex="0" data-tip="{esc(tip)}"/>')
            opacity = ' fill-opacity="0.75"' if chart["kind"] == "scatter" else ""
            out.append(f'<circle class="dot" cx="{cx:.1f}" cy="{cy:.1f}" r="{radius}" fill="{color}"{opacity}/>')

    # Direct labels at line ends, nudged apart so they never overlap.
    if 1 < len(end_labels) <= 4:
        end_labels.sort(key=lambda e: e[1])
        for j in range(1, len(end_labels)):
            if end_labels[j][1] - end_labels[j - 1][1] < 15:
                end_labels[j][1] = end_labels[j - 1][1] + 15
        for x, y, label, color in end_labels:
            out.append(f'<text class="endlabel" x="{x + 10:.1f}" y="{y + 4:.1f}">{esc(label)}</text>')
    out.append("</g></svg>")

    legend = ""
    if len(series) >= 2:
        items = "".join(f'<span><i class="swatch" style="background:{_series_color(s["key"], i)}"></i>{esc(s["label"])}</span>'
                        for i, s in enumerate(series))
        if diagonal:
            items += '<span><i class="swatch" style="background:var(--reference)"></i>Beklenen / eşitlik</span>'
        legend = f'<div class="legend">{items}</div>'
    elif diagonal:
        legend = '<div class="legend"><span><i class="swatch" style="background:var(--reference)"></i>Tam eşitlik</span></div>'

    data_rows = []
    for s in chart["series"]:
        for p in sorted(s["points"], key=lambda p: p[0]):
            data_rows.append([s["label"], _fmt_value(p[0]), _fmt_value(p[1])])
    data_table = render_table({"columns": ["Seri", chart["x_label"], chart["y_label"]], "rows": data_rows})

    return (f'<div class="card"><h3 id="{chart_id}-title">{esc(chart["title"])}</h3>'
            f'<p class="muted">{esc(chart.get("subtitle", ""))}</p>{legend}<p class="muted scrollhint">Grafiği yana kaydırabilirsiniz.</p>'
            f'<div class="chart">{"".join(out)}<div class="tooltip" role="status"></div></div>'
            f'<details><summary>Grafiğin verileri (tablo)</summary>{data_table}</details></div>')


def _fmt_value(v) -> str:
    if isinstance(v, float):
        return f"{v:,.4g}" if abs(v) < 1e5 else f"{v:,.0f}"
    if isinstance(v, int):
        return f"{v:,}"
    return str(v)


# --------------------------------------------------------------------------
# Page
# --------------------------------------------------------------------------

def render_table(table: Dict) -> str:
    head = "".join(f"<th>{esc(c)}</th>" for c in table["columns"])
    body = "".join("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in row) + "</tr>" for row in table["rows"])
    title = f'<h3>{esc(table["title"])}</h3>' if table.get("title") else ""
    return f'{title}<div class="table-wrap"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def render_tiles(tiles: List[Dict]) -> str:
    if not tiles:
        return ""
    return '<div class="tiles">' + "".join(
        f'<div class="tile"><div class="label">{esc(t["label"])}</div><div class="value">{esc(t["value"])}</div>'
        f'<div class="detail">{esc(t.get("detail", ""))}</div></div>' for t in tiles) + "</div>"


def render_section(section: Dict) -> str:
    parts = [f'<section id="{esc(section["id"])}"><h2>{esc(section["title"])}</h2>',
             f'<p>{esc(section.get("intro", ""))}</p>']
    if section.get("skipped"):
        parts.append(f'<p class="skipped muted">Atlandı: {esc(section["skipped"])}</p></section>')
        return "".join(parts)
    if section.get("error"):
        parts.append(f'<p class="error">Hata: {esc(section["error"])}</p>')
    if section.get("how_to_read"):
        parts.append(f'<div class="howto"><b>Nasıl okunur:</b> {esc(section["how_to_read"])}</div>')
    parts.append(render_tiles(section.get("tiles", [])))
    for i, chart in enumerate(section.get("charts", [])):
        parts.append(render_chart(chart, f'{section["id"]}-chart{i}'))
    for table in section.get("tables", []):
        parts.append(f'<div class="card">{render_table(table)}</div>')
    parts.append("</section>")
    return "".join(parts)


def render_report(results: Dict) -> str:
    env_rows = [[k, v] for k, v in results["environment"].items()]
    nav = "".join(f'<a href="#{esc(s["id"])}">{esc(s["title"])}</a>' for s in results["sections"])
    summary_tiles = [t for s in results["sections"] for t in s.get("tiles", [])[:1]]
    body = "".join(render_section(s) for s in results["sections"])
    return f"""<!doctype html>
<html lang="tr">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>blastcpp doğrulama raporu</title>
<style>{CSS}</style>
</head>
<body>
<div class="viz-root">
<main>
<h1>blastcpp doğrulama raporu</h1>
<p class="muted">{esc(results["generated"])} · {esc(results["mode"])}</p>
<nav>{nav}</nav>
<div class="howto"><b>Bu rapor ne gösteriyor:</b> blastcpp, aynı skor parametreleriyle (ödül 2, ceza −3, boşluk 5/2,
kelime boyutu 11, DUST açık) çalışan NCBI BLAST+ blastn ile karşılaştırıldı. "blastcpp (gap trigger kapalı)"
satırları, gapped uzatma eşiği kapatıldığında elde edilen eski davranışı gösterir. Grafiklerde noktaların üzerine
gelince değerler görünür; her grafiğin altında verileri tablo olarak açabilirsiniz.</div>
{render_tiles(summary_tiles)}
{body}
<h2>Ortam</h2>
<div class="card env">{render_table({"columns": ["Bilgi", "Değer"], "rows": env_rows})}</div>
</main>
</div>
<script>{SCRIPT}</script>
</body>
</html>
"""


if __name__ == "__main__":
    # Re-render an existing results.json:  python3 validation/report/render.py results.json [report.html]
    import json
    import os
    import sys
    src = sys.argv[1]
    dst = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(src)), "report.html")
    with open(src, encoding="utf-8") as fh:
        data = json.load(fh)
    with open(dst, "w", encoding="utf-8") as fh:
        fh.write(render_report(data))
    print(dst)
