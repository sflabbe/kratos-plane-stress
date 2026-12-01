#!/usr/bin/env python3
"""Task 05 — reproducible figures (stdlib only, writes SVG) into
results/constitutive_performance/plots/:

  combined_cost_per_workload.svg  median ns/call, combined stress+tangent, all laws x workloads (log y)
  stress_cost_elastic_vs_plastic.svg  stress-only median, elastic (A,B,F1) vs plastic (C,D,E,F2,G) workloads
  accepted_increment_cost.svg     workload H: eval / finalize / total ns per accepted increment per law
  accuracy_vs_cost.svg            uniaxial refinement: endpoint error vs fine BE reference vs measured total time
  timing_variability.svg          combined-op p10/median/p90 whiskers per workload per law
  python_interface_overhead.svg   API-level vs native median ns/call (stock, workload A/C/H)

Run from the repository root:  python3 scripts/plot_constitutive_performance.py
"""
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "constitutive_performance"
PLOTS = RES / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)

W, H = 860, 520
MARGIN = 70
LAW_COLORS = {"stock": "#d62728", "j2": "#9467bd", "projected": "#1f77b4"}
LAW_LABELS = {"stock": "stock (numerical tangent)", "j2": "constrained 3D H=0", "projected": "projected (analytical)"}


def read_csv(name):
    with (RES / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


class Svg:
    def __init__(self):
        self.parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
                      f'viewBox="0 0 {W} {H}" font-family="sans-serif" font-size="11">',
                      f'<rect width="{W}" height="{H}" fill="white"/>']

    def line(self, x1, y1, x2, y2, stroke="black", width=1.0, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.parts.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                          f'stroke="{stroke}" stroke-width="{width}"{d}/>')

    def rect(self, x, y, w, h, fill, stroke="black"):
        self.parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
                          f'fill="{fill}" stroke="{stroke}" stroke-width="0.7"/>')

    def text(self, x, y, s, anchor="start", size=11, rotate=None, fill="black"):
        tr = f' transform="rotate({rotate} {x:.2f} {y:.2f})"' if rotate else ""
        self.parts.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" '
                          f'font-size="{size}" fill="{fill}"{tr}>{s}</text>')

    def polyline(self, pts, stroke, width=1.5, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        p = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        self.parts.append(f'<polyline points="{p}" fill="none" stroke="{stroke}" stroke-width="{width}"{d}/>')

    def circle(self, x, y, r, fill):
        self.parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{fill}"/>')

    def save(self, name):
        self.parts.append("</svg>")
        (PLOTS / name).write_text("\n".join(self.parts), encoding="utf-8")


def log_axes(svg, xmin, xmax, ymin, ymax, xlabel, ylabel, title):
    """Log-y axes (linear x)."""
    x0, y0 = MARGIN, H - MARGIN
    x1, y1 = W - 30, 34

    def sx(x):
        return x0 + (x - xmin) / (xmax - xmin) * (x1 - x0)

    def sy(y):
        return y0 - (math.log10(y) - math.log10(ymin)) / (math.log10(ymax) - math.log10(ymin)) * (y0 - y1)
    svg.line(x0, y0, x1, y0)
    svg.line(x0, y0, x0, y1)
    for i in range(6):
        xv = xmin + (xmax - xmin) * i / 5
        svg.line(sx(xv), y0, sx(xv), y0 + 4)
        svg.text(sx(xv), y0 + 15, f"{xv:.3g}", anchor="middle", size=9)
    import math as m
    e0, e1 = m.floor(m.log10(ymin)), m.ceil(m.log10(ymax))
    for e in range(e0, e1 + 1):
        yv = 10.0 ** e
        if yv < ymin or yv > ymax:
            continue
        svg.line(x0 - 4, sy(yv), x0, sy(yv))
        svg.text(x0 - 6, sy(yv) + 3, f"1e{e}", anchor="end", size=9)
    svg.text((x0 + x1) / 2, H - 10, xlabel, anchor="middle")
    svg.text(16, (y0 + y1) / 2, ylabel, anchor="middle", rotate=-90)
    svg.text((x0 + x1) / 2, 18, title, anchor="middle", size=12)
    return sx, sy


def lin_axes(svg, xmin, xmax, ymin, ymax, xlabel, ylabel, title):
    x0, y0 = MARGIN, H - MARGIN
    x1, y1 = W - 30, 34

    def sx(x):
        return x0 + (x - xmin) / (xmax - xmin) * (x1 - x0)

    def sy(y):
        return y0 - (y - ymin) / (ymax - ymin) * (y0 - y1)
    svg.line(x0, y0, x1, y0)
    svg.line(x0, y0, x0, y1)
    for i in range(6):
        xv = xmin + (xmax - xmin) * i / 5
        svg.line(sx(xv), y0, sx(xv), y0 + 4)
        svg.text(sx(xv), y0 + 15, f"{xv:.3g}", anchor="middle", size=9)
        yv = ymin + (ymax - ymin) * i / 5
        svg.line(x0 - 4, sy(yv), x0, sy(yv))
        svg.text(x0 - 6, sy(yv) + 3, f"{yv:.3g}", anchor="end", size=9)
    svg.text((x0 + x1) / 2, H - 10, xlabel, anchor="middle")
    svg.text(16, (y0 + y1) / 2, ylabel, anchor="middle", rotate=-90)
    svg.text((x0 + x1) / 2, 18, title, anchor="middle", size=12)
    return sx, sy


def legend(svg, keys, colors, labels):
    for i, k in enumerate(keys):
        svg.line(W - 250, 40 + 16 * i, W - 228, 40 + 16 * i, colors[k], 3)
        svg.text(W - 222, 44 + 16 * i, labels[k], size=10)


def summary_by():
    rows = read_csv("native_timing_summary.csv")
    d = {(r["law"], r["workload"], r["op"]): r for r in rows}
    return d


def plot_combined():
    d = summary_by()
    workloads = sorted({r["workload"] for r in read_csv("native_timing_summary.csv")})
    laws = ("stock", "j2", "projected")
    vals = [float(d[(l, w, "combined")]["median_ns_per_call"]) for w in workloads for l in laws]
    svg = Svg()
    sx, sy = log_axes(svg, -0.5, len(workloads) - 0.5, 5.0, max(vals) * 3, "workload",
                      "median ns/call (log)", "Combined stress+tangent evaluation, median of all batches and runs")
    bw = 0.8 / len(laws)
    for wi, w in enumerate(workloads):
        for li, l in enumerate(laws):
            v = float(d[(l, w, "combined")]["median_ns_per_call"])
            x = wi - 0.4 + bw * (li + 0.5)
            svg.rect(sx(x) - 8, sy(v), 16, sy(5.0) - sy(v), LAW_COLORS[l])
            svg.text(sx(x), sy(v) - 4, f"{v:.0f}", anchor="middle", size=8)
        svg.text(sx(wi), H - MARGIN + 30, w.replace("_", " "), anchor="middle", size=8, rotate=-18)
    legend(svg, laws, LAW_COLORS, LAW_LABELS)
    svg.save("combined_cost_per_workload.svg")


def plot_elastic_vs_plastic():
    d = summary_by()
    elastic = ("A_elastic_virgin", "B_elastic_after_plastic", "F1_near_yield_elastic")
    plastic = ("C_plastic_virgin", "D_plastic_nonvirgin", "E_nonproportional_plastic",
               "F2_near_yield_plastic", "G_large_overstress")
    laws = ("stock", "j2", "projected")
    groups = [("elastic (A,B,F1)", elastic), ("plastic (C,D,E,F2,G)", plastic)]
    vals = []
    for _, ws in groups:
        for w in ws:
            for l in laws:
                vals.append(float(d[(l, w, "stress")]["median_ns_per_call"]))
    svg = Svg()
    sx, sy = log_axes(svg, -0.5, len(groups) - 0.5, 5.0, max(vals) * 3, "regime",
                      "stress-only median ns/call (log)", "Stress-only evaluation: elastic vs plastic regimes")
    bw = 0.8 / (len(laws) * 3)
    for gi, (glabel, ws) in enumerate(groups):
        for wi, w in enumerate(ws):
            for li, l in enumerate(laws):
                v = float(d[(l, w, "stress")]["median_ns_per_call"])
                x = gi - 0.4 + bw * (wi * len(laws) + li + 0.5)
                svg.rect(sx(x) - 6, sy(v), 12, sy(5.0) - sy(v), LAW_COLORS[l])
        svg.text(sx(gi), H - MARGIN + 18, glabel, anchor="middle", size=10)
    legend(svg, laws, LAW_COLORS, LAW_LABELS)
    svg.save("stress_cost_elastic_vs_plastic.svg")


def plot_increment():
    d = summary_by()
    laws = ("stock", "j2", "projected")
    ops = ("increment_eval", "increment_finalize", "increment_total")
    op_labels = {"increment_eval": "evaluate", "increment_finalize": "finalize", "increment_total": "total"}
    vals = [float(d[(l, "H_mixed_history", o)]["median_ns_per_call"]) for l in laws for o in ops]
    svg = Svg()
    sx, sy = log_axes(svg, -0.5, len(laws) - 0.5, 5.0, max(vals) * 3, "law",
                      "ns per accepted increment (log)",
                      "Workload H (96 accepted increments): cost per accepted increment")
    bw = 0.8 / len(ops)
    for li, l in enumerate(laws):
        for oi, o in enumerate(ops):
            v = float(d[(l, "H_mixed_history", o)]["median_ns_per_call"])
            x = li - 0.4 + bw * (oi + 0.5)
            shade = {"increment_eval": 0.45, "increment_finalize": 0.7, "increment_total": 1.0}[o]
            c = LAW_COLORS[l]
            svg.rect(sx(x) - 10, sy(v), 20, sy(5.0) - sy(v), c, )
            svg.text(sx(x), sy(v) - 4, f"{v:.0f}", anchor="middle", size=8)
        svg.text(sx(li), H - MARGIN + 18, LAW_LABELS[l], anchor="middle", size=9)
    for oi, o in enumerate(ops):
        svg.text(sx(-0.4 + bw * (oi + 0.5)), H - MARGIN + 32, op_labels[o], anchor="middle", size=8)
    svg.save("accepted_increment_cost.svg")


def plot_accuracy_vs_cost():
    rows = read_csv("increment_refinement_cost.csv")
    laws = ("stock", "j2", "projected")
    svg = Svg()
    # x: total measured time for the path (s), y: endpoint error vs fine BE (MPa), log-log
    pts = {l: [] for l in laws}
    for r in rows:
        l, n = r["law"], int(r["n_increments"])
        t = float(r["total_seconds"])
        err = max(float(r["err_vs_fine_be_n4096_mpa"]), 1e-12)
        pts[l].append((t, err, n))
    all_t = [p[0] for v in pts.values() for p in v]
    all_e = [p[1] for v in pts.values() for p in v]
    x0, y0 = MARGIN, H - MARGIN
    x1, y1 = W - 30, 34

    def sx(x):
        return x0 + (math.log10(x) - math.log10(min(all_t))) / (math.log10(max(all_t)) - math.log10(min(all_t))) * (x1 - x0)

    def sy(y):
        return y0 - (math.log10(y) - math.log10(min(all_e))) / (math.log10(max(all_e)) - math.log10(min(all_e))) * (y0 - y1)
    svg.line(x0, y0, x1, y0)
    svg.line(x0, y0, x0, y1)
    import math as m
    for e in range(m.floor(m.log10(min(all_t))), m.ceil(m.log10(max(all_t))) + 1):
        xv = 10.0 ** e
        svg.line(sx(xv), y0, sx(xv), y0 + 4)
        svg.text(sx(xv), y0 + 15, f"1e{e}", anchor="middle", size=9)
    for e in range(m.floor(m.log10(min(all_e))), m.ceil(m.log10(max(all_e))) + 1):
        yv = 10.0 ** e
        svg.line(x0 - 4, sy(yv), x0, sy(yv))
        svg.text(x0 - 6, sy(yv) + 3, f"1e{e}", anchor="end", size=9)
    svg.text((x0 + x1) / 2, H - 10, "total constitutive time for uniaxial path exx 0->0.002 [s] (log)", anchor="middle")
    svg.text(16, (y0 + y1) / 2, "endpoint |err| vs fine BE reference (n=4096) [MPa] (log)", anchor="middle", rotate=-90)
    svg.text((x0 + x1) / 2, 18, "Accuracy vs measured cost: uniaxial-strain refinement (median rep)", anchor="middle", size=12)
    for l in laws:
        # median rep per n
        byn = defaultdict(list)
        for t, e, n in pts[l]:
            byn[n].append((t, e))
        series = sorted((statistics.median([p[0] for p in v]), statistics.median([p[1] for p in v]), n)
                        for n, v in byn.items())
        svg.polyline([(sx(t), sy(e)) for t, e, _ in series], LAW_COLORS[l], 2)
        for t, e, n in series:
            svg.circle(sx(t), sy(e), 3, LAW_COLORS[l])
            svg.text(sx(t) + 5, sy(e) - 5, f"n={n}", size=8)
    legend(svg, laws, LAW_COLORS, LAW_LABELS)
    svg.save("accuracy_vs_cost.svg")


def plot_variability():
    rows = read_csv("native_timing_summary.csv")
    raw = read_csv("native_timing_raw.csv")
    workloads = sorted({r["workload"] for r in rows})
    laws = ("stock", "j2", "projected")
    groups = defaultdict(list)
    for r in raw:
        if r["op"] == "combined":
            groups[(r["law"], r["workload"])].append(float(r["ns_per_call"]))
    allv = [v for vals in groups.values() for v in vals]
    svg = Svg()
    sx, sy = log_axes(svg, -0.5, len(workloads) - 0.5, 5.0, max(allv) * 2, "workload",
                      "combined ns/call, p10/median/p90 (log)", "Timing variability across all batches and process runs")
    bw = 0.8 / len(laws)
    for wi, w in enumerate(workloads):
        for li, l in enumerate(laws):
            vals = sorted(groups[(l, w)])
            med = statistics.median(vals)
            p10 = vals[int(0.10 * (len(vals) - 1))]
            p90 = vals[int(0.90 * (len(vals) - 1))]
            x = sx(wi - 0.4 + bw * (li + 0.5))
            svg.line(x, sy(p10), x, sy(p90), LAW_COLORS[l], 1.2)
            svg.line(x - 6, sy(p10), x + 6, sy(p10), LAW_COLORS[l], 1.2)
            svg.line(x - 6, sy(p90), x + 6, sy(p90), LAW_COLORS[l], 1.2)
            svg.circle(x, sy(med), 3.5, LAW_COLORS[l])
        svg.text(sx(wi), H - MARGIN + 30, w.replace("_", " "), anchor="middle", size=8, rotate=-18)
    legend(svg, laws, LAW_COLORS, LAW_LABELS)
    svg.save("timing_variability.svg")


def plot_python_overhead():
    native = summary_by()
    py = read_csv("python_interface_timing.csv")
    laws = ("stock", "j2", "projected")
    sel = ("A_elastic_virgin", "C_plastic_virgin", "H_mixed_history")
    pyg = defaultdict(list)
    for r in py:
        if r["op"] in ("stress", "increment"):
            pyg[(r["law"], r["workload"], r["op"])].append(float(r["ns_per_call"]))
    svg = Svg()
    combos = [(l, w, "stress") for l in laws for w in sel[:2]] + [(l, "H_mixed_history", "increment") for l in laws]
    xlabels = [f"{l} {w.split('_')[0]} stress" for l, w, _ in combos[:6]] + [f"{l} H increment" for l, _, _ in combos[6:]]
    vals = []
    for l, w, op in combos:
        vals.append(float(native[(l, w, "combined" if op == "increment" else "stress")]["median_ns_per_call"]))
        vals.append(statistics.median(pyg[(l, w, op)]))
    sx, sy = log_axes(svg, -0.5, len(combos) - 0.5, 5.0, max(vals) * 3, "law / workload / op",
                      "median ns/call (log)", "Native kernel vs Python-API median (same workloads; API includes interpreter overhead)")
    for ci, (l, w, op) in enumerate(combos):
        nv = float(native[(l, w, "combined" if op == "increment" else "stress")]["median_ns_per_call"])
        pv = statistics.median(pyg[(l, w, op)])
        svg.rect(sx(ci) - 16, sy(nv), 14, sy(5.0) - sy(nv), LAW_COLORS[l])
        svg.rect(sx(ci) + 2, sy(pv), 14, sy(5.0) - sy(pv), LAW_COLORS[l], )
        svg.parts.append(f'<rect x="{sx(ci)+2:.2f}" y="{sy(pv):.2f}" width="14" height="{sy(5.0)-sy(pv):.2f}" '
                         f'fill="none" stroke="{LAW_COLORS[l]}" stroke-width="2" stroke-dasharray="3,2"/>')
        svg.text(sx(ci), H - MARGIN + 28, xlabels[ci], anchor="middle", size=8, rotate=-18)
    svg.text(W - 260, 40, "filled: native C++ (stress / increment_total)", size=10)
    svg.text(W - 260, 56, "dashed outline: Python API (stress / increment)", size=10)
    svg.save("python_interface_overhead.svg")


def main():
    plot_combined()
    plot_elastic_vs_plastic()
    plot_increment()
    plot_accuracy_vs_cost()
    plot_variability()
    plot_python_overhead()
    print(f"wrote {sorted(p.name for p in PLOTS.glob('*.svg'))}")


if __name__ == "__main__":
    main()
