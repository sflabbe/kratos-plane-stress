#!/usr/bin/env python3
"""Task 04 reproducible plots (stdlib only, writes SVG).

Reads results/scientific_qualification/*.csv and writes
results/scientific_qualification/plots/*.svg:

- stress_vs_axial_strain.svg   sigma_x, sigma_y vs ex (fine refinement, 4 methods)
- stress_path_sigmax_sigmay.svg  sigma_x-sigma_y path with the yield ellipse
- refinement_endpoints.svg     endpoint (ex=0.02) sigma_x/sigma_y vs refinement level
- newton_iterations.svg        max/mean Newton iterations, zero vs lower-bound start
- virgin_errors.svg            virgin-campaign error histogram (log scale)

Run from the repository root:  python3 scripts/plot_scientific_qualification.py
"""
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "scientific_qualification"
PLOTS = RES / "plots"

W, H = 720, 480
MARGIN = 60


def read_csv(name):
    with (RES / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class Svg:
    def __init__(self):
        self.parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
                      f'viewBox="0 0 {W} {H}" font-family="sans-serif" font-size="11">',
                      f'<rect width="{W}" height="{H}" fill="white"/>']

    def line(self, x1, y1, x2, y2, stroke="black", width=1.0, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.parts.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                          f'stroke="{stroke}" stroke-width="{width}"{d}/>')

    def text(self, x, y, s, anchor="start", size=11, rotate=None):
        tr = f' transform="rotate({rotate} {x:.2f} {y:.2f})"' if rotate else ""
        self.parts.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" '
                          f'font-size="{size}"{tr}>{s}</text>')

    def polyline(self, pts, stroke, width=1.5, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        p = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        self.parts.append(f'<polyline points="{p}" fill="none" stroke="{stroke}" '
                          f'stroke-width="{width}"{d}/>')

    def circle(self, x, y, r, fill):
        self.parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{fill}"/>')

    def save(self, name):
        self.parts.append("</svg>")
        (PLOTS / name).write_text("\n".join(self.parts), encoding="utf-8")


def axes(svg, xmin, xmax, ymin, ymax, xlabel, ylabel, title):
    x0, y0 = MARGIN, H - MARGIN
    x1, y1 = W - 20, 30

    def sx(x):
        return x0 + (x - xmin) / (xmax - xmin) * (x1 - x0)

    def sy(y):
        return y0 - (y - ymin) / (ymax - ymin) * (y0 - y1)
    svg.line(x0, y0, x1, y0)
    svg.line(x0, y0, x0, y1)
    for i in range(6):
        xv = xmin + (xmax - xmin) * i / 5
        svg.line(sx(xv), y0, sx(xv), y0 + 4)
        svg.text(sx(xv), y0 + 16, f"{xv:.3g}", anchor="middle", size=9)
        yv = ymin + (ymax - ymin) * i / 5
        svg.line(x0 - 4, sy(yv), x0, sy(yv))
        svg.text(x0 - 6, sy(yv) + 3, f"{yv:.3g}", anchor="end", size=9)
    svg.text((x0 + x1) / 2, H - 12, xlabel, anchor="middle")
    svg.text(14, (y0 + y1) / 2, ylabel, anchor="middle", rotate=-90)
    svg.text((x0 + x1) / 2, 18, title, anchor="middle", size=12)
    return sx, sy


COLORS = {"native_projected": "#1f77b4", "modal_be_reference": "#2ca02c",
          "constrained_3d_reference": "#9467bd", "route39_reconstructed": "#d62728"}
LABELS = {"native_projected": "native projected", "modal_be_reference": "modal BE reference",
          "constrained_3d_reference": "constrained 3D reference", "route39_reconstructed": "route (39) direct"}


def plot_stress_vs_ex():
    rows = read_csv("literature_path_curves.csv")
    svg = Svg()
    sx, sy = axes(svg, 0.0, 0.0205, -100.0, 420.0, "epsilon_xx", "stress [MPa]",
                  "Second 2023 counterexample: stress vs axial strain (4000 increments per 1%)")
    for comp, label, dash in (("sigma_x", "sigma_x", None), ("sigma_y", "sigma_y", "5,3")):
        for method in COLORS:
            pts = [(float(r["ex"]), float(r[comp])) for r in rows
                   if r["method"] == method and r["refinement"] == "4000"]
            if pts:
                svg.polyline([(sx(x), sy(y)) for x, y in pts], COLORS[method], 1.5, dash)
    for i, (method, c) in enumerate(COLORS.items()):
        svg.line(W - 210, 40 + 16 * i, W - 190, 40 + 16 * i, c, 3)
        svg.text(W - 185, 44 + 16 * i, LABELS[method], size=10)
    svg.text(W - 210, 40 + 16 * len(COLORS) + 6, "solid: sigma_x, dashed: sigma_y", size=9)
    svg.save("stress_vs_axial_strain.svg")


def plot_path():
    rows = read_csv("literature_path_curves.csv")
    svg = Svg()
    sx, sy = axes(svg, -100.0, 420.0, -100.0, 150.0, "sigma_x [MPa]", "sigma_y [MPa]",
                  "Stress path in the sigma_x-sigma_y plane (4000 increments per 1%)")
    # yield ellipse q = fy = 400: sx^2 - sx sy + sy^2 = 400^2.
    # M = [[1,-1/2],[-1/2,1]] has eigenvalues 3/2, 1/2 along (1,-1)/sqrt2, (1,1)/sqrt2.
    fy = 400.0
    ell = []
    for k in range(721):
        a = 2 * math.pi * k / 720
        ca, sa = math.cos(a), math.sin(a)
        x = fy * (ca / math.sqrt(3.0) + sa / 1.0)
        y = fy * (-ca / math.sqrt(3.0) + sa / 1.0)
        ell.append((x, y))
    svg.polyline([(sx(x), sy(y)) for x, y in ell], "black", 1.2, "4,3")
    svg.text(sx(330), sy(-60), "q = fy = 400 MPa", size=9)
    for method in COLORS:
        pts = [(float(r["sigma_x"]), float(r["sigma_y"])) for r in rows
               if r["method"] == method and r["refinement"] == "4000"]
        svg.polyline([(sx(x), sy(y)) for x, y in pts], COLORS[method], 1.5)
    for i, (method, c) in enumerate(COLORS.items()):
        svg.line(W - 210, 40 + 16 * i, W - 190, 40 + 16 * i, c, 3)
        svg.text(W - 185, 44 + 16 * i, LABELS[method], size=10)
    svg.save("stress_path_sigmax_sigmay.svg")


def plot_refinement():
    rows = read_csv("literature_path_refinement.csv")
    svg = Svg()
    levels = sorted({int(r["refinement"]) for r in rows}, reverse=True)
    xpos = {lv: i for i, lv in enumerate(levels)}
    sx, sy = axes(svg, -0.5, len(levels) - 0.5, -100.0, 420.0, "refinement (increments per 1% ex)",
                  "endpoint stress at ex=0.02 [MPa]",
                  "Endpoint comparison at each refinement level")
    for method in COLORS:
        for comp, dash in (("sigma_x", None), ("sigma_y", "5,3")):
            pts = [(xpos[int(r["refinement"])], float(r[comp])) for r in rows if r["method"] == method]
            if pts:
                svg.polyline([(sx(x), sy(y)) for x, y in pts], COLORS[method], 1.5, dash)
    for lv, i in xpos.items():
        svg.text(sx(i), H - MARGIN + 16, str(lv), anchor="middle", size=9)
    for i, (method, c) in enumerate(COLORS.items()):
        svg.line(W - 210, 40 + 16 * i, W - 190, 40 + 16 * i, c, 3)
        svg.text(W - 185, 44 + 16 * i, LABELS[method], size=10)
    svg.text(W - 210, 40 + 16 * len(COLORS) + 6, "solid: sigma_x, dashed: sigma_y", size=9)
    svg.save("refinement_endpoints.svg")


def plot_newton():
    rows = read_csv("newton_convergence.csv")
    agg = [r for r in rows if r.get("start") in ("zero", "lower") and r.get("max_iterations")]
    svg = Svg()
    n = len(agg)
    sx, sy = axes(svg, -0.5, n - 0.5, 0.0, max(8.0, max(float(r["max_iterations"]) for r in agg) + 1),
                  "campaign configuration (see newton_convergence.csv)", "Newton iterations",
                  "Scalar consistency Newton: zero vs lower-bound start (identical tolerance)")
    width = 0.35
    for i, r in enumerate(agg):
        color = "#1f77b4" if r["start"] == "zero" else "#d62728"
        mx, mean = float(r["max_iterations"]), float(r["mean_iterations"])
        x = sx(i + (-width / 2 if r["start"] == "zero" else width / 2))
        svg.line(x, sy(0), x, sy(mx), color, 4)
        svg.line(x - 4, sy(mean), x + 4, sy(mean), color, 2)
    svg.line(W - 190, 40, W - 170, 40, "#1f77b4", 4)
    svg.text(W - 165, 44, "zero start (max bar, mean tick)", size=10)
    svg.line(W - 190, 56, W - 170, 56, "#d62728", 4)
    svg.text(W - 165, 60, "lower-bound start (max bar, mean tick)", size=10)
    svg.save("newton_iterations.svg")


def plot_virgin_errors():
    rows = read_csv("virgin_campaign.csv")
    errs = sorted(float(r["err_mpa"]) for r in rows)
    import math as m
    lo = m.log10(max(errs[0], 1e-16))
    hi = m.log10(max(errs[-1], 1e-15))
    bins = [lo + (hi - lo) * i / 40 for i in range(41)]
    counts = [0] * 40
    for e in errs:
        b = min(39, int((m.log10(max(e, 1e-16)) - lo) / (hi - lo) * 40))
        counts[b] += 1
    svg = Svg()
    cmax = max(counts)
    sx, sy = axes(svg, lo, hi, 0.0, cmax * 1.05, "log10 max component error [MPa]",
                  "states", "Virgin campaign: native vs modal BE, 20000 states")
    for i, c in enumerate(counts):
        if c:
            x0 = sx(bins[i])
            x1 = sx(bins[i + 1])
            svg.parts.append(f'<rect x="{x0:.2f}" y="{sy(c):.2f}" width="{max(x1 - x0 - 1, 1):.2f}" '
                             f'height="{sy(0) - sy(c):.2f}" fill="#1f77b4"/>')
    svg.save("virgin_errors.svg")


def main():
    PLOTS.mkdir(parents=True, exist_ok=True)
    plot_stress_vs_ex()
    plot_path()
    plot_refinement()
    plot_newton()
    plot_virgin_errors()
    summary = json.loads((RES / "summary.json").read_text(encoding="utf-8")) if (RES / "summary.json").exists() else {}
    print("wrote", sorted(p.name for p in PLOTS.glob("*.svg")))
    return summary


if __name__ == "__main__":
    main()
