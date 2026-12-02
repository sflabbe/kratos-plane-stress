"""Reproduce the evidence figures as standalone vector plots."""
import csv
import math
import sys
from html import escape
from pathlib import Path

PALETTE = ("#165a91", "#bb4b25", "#227855", "#7445a2", "#a27408", "#4d667b")


def chart(root, name, title, xlabel, ylabel, series, log_y=False):
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="820" height="510" viewBox="0 0 820 510">',
           '<rect width="820" height="510" fill="white"/>',
           '<g font-family="sans-serif" font-size="12" fill="#172c3c">']
    left, top, width, height = 98, 68, 680, 322
    transformed = [(label, [(x, math.log10(max(y, 1e-16)) if log_y else y) for x, y in pts])
                   for label, pts in series if pts]
    points = [p for _, pts in transformed for p in pts]
    if not points:
        raise ValueError(f"No data for {title}")
    xx, yy = zip(*points)
    xmin, xmax = min(xx), max(xx)
    ymin, ymax = min(yy), max(yy)
    dx, dy = xmax-xmin or 1., ymax-ymin or 1.
    xmin, xmax = xmin-dx*.04, xmax+dx*.04
    ymin, ymax = ymin-dy*.04, ymax+dy*.04

    def pos(x, y):
        return left+(x-xmin)/(xmax-xmin)*width, top+(ymax-y)/(ymax-ymin)*height

    def label(x, y, value, anchor="middle", extra=""):
        svg.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" {extra}>{escape(value)}</text>')

    label(410, 31, title, extra='font-size="19" font-weight="600"')
    label(left+width/2, 431, xlabel)
    label(23, top+height/2, ylabel, extra=f'transform="rotate(-90 23 {top+height/2})"')
    for i in range(6):
        xval, yval = xmin+(xmax-xmin)*i/5, ymin+(ymax-ymin)*i/5
        x, y = pos(xval, yval)
        svg.append(f'<path d="M{x:.2f} {top}v{height}M{left} {y:.2f}h{width}" '
                   'fill="none" stroke="#dce5eb"/>')
        label(x, top+height+17, f"{xval:.3g}")
        label(left-8, y+4, f"{10**yval:.1e}" if log_y else f"{yval:.3g}", "end")
    svg.append(f'<rect x="{left}" y="{top}" width="{width}" height="{height}" '
               'fill="none" stroke="#60717d"/>')
    for i, (name_, pts) in enumerate(transformed):
        color = PALETTE[i % len(PALETTE)]
        dash = "" if i % 3 == 0 else (' stroke-dasharray="6 3"' if i % 3 == 1 else ' stroke-dasharray="2 3"')
        xy = [pos(x, y) for x, y in pts]
        rendered = " ".join(f"{x:.2f},{y:.2f}" for x, y in xy)
        svg.append(f'<polyline points="{rendered}" stroke="{color}" stroke-width="2" fill="none"{dash}/>')
        if len(pts) <= 24:
            svg.extend(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="2.7" fill="{color}"/>' for x, y in xy)
        x, y = left+(i % 3)*228, 457+(i//3)*21
        svg.append(f'<path d="M{x} {y}h20" stroke="{color}" stroke-width="2"{dash}/>')
        label(x+26, y+4, name_, "start")
    svg.extend(['</g>', '</svg>'])
    (root / f"{name}.svg").write_text("\n".join(svg)+"\n", encoding="utf-8", newline="\n")


def source(root, name):
    with (root / f"{name}.csv").open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def xy(rows, x, y):
    return [(float(row[x]), float(row[y])) for row in rows if row.get(x) and row.get(y)]


def select(rows, **keys):
    return [r for r in rows if all(r.get(k) == v for k, v in keys.items())]


def figures(out):
    root = out / "figures"
    root.mkdir(exist_ok=True)
    membrane = select(source(out, "membrane_comparison"), case="M01", family="MITC4", series="primary")
    comparison = [(law, xy(select(membrane, law=law), "U_mm", "Fx_N")) for law in ("P", "C", "S")]
    comparison.append(("Uniaxial reference", xy(select(membrane, law="P"), "ref_U_mm", "ref_Fx_N")))
    chart(root, "membrane_load_displacement", "M01 axial loading, unloading and reloading",
          "End extension [mm]", "Axial force [N]", comparison)
    bending = select(source(out, "bending_comparison"), family="MITC4", series="primary")
    comparison = [(law, xy(select(bending, law=law), "k_per_mm", "My_Nmm")) for law in ("P", "C", "S")]
    comparison.append(("Simpson reference", xy(select(bending, law="P"), "ref_k_per_mm", "ref_My_Nmm")))
    chart(root, "moment_curvature", "B01 cylindrical moment–curvature response",
          "Curvature [1/mm]", "Total end moment [N mm]", comparison)
    chart(root, "cantilever_cycle", "B01 applied and support moment throughout the cycle",
          "Accepted step", "Moment [N mm]",
          [(label, xy(select(bending, law="P"), "step", column))
           for label, column in (("Applied", "My_Nmm"), ("Support", "left_My_Nmm"))])
    plate = select(source(out, "plate_comparison"), series="primary", law="P")
    comparison = [(family, xy(select(plate, family=family), "W_mm", "Fz_N"))
                  for family in ("MITC4", "CSDSG3")]
    chart(root, "plate_load_displacement", "P01 sinusoidal pressure cycle",
          "Center deflection [mm]", "Applied vertical load [N]", comparison)
    history = select(source(out, "material_history_checks"), series="primary",
                     case="B01", family="MITC4", law="P")
    chart(root, "thickness_yielding", "B01 thickness point plastic history",
          "Accepted step", "Maximum equivalent plastic strain",
          [(f"z = {float(group[0]['z_mm']):g} mm", xy(group, "step", "max_alpha"))
           for i in range(5) if (group := select(history, layer=str(i)))])
    newton = select(source(out, "global_newton_history"), series="primary", case="B02", family="MITC4")
    p = max(select(newton, law="P"), key=lambda r: int(r["iteration"]))
    chart(root, "global_newton", f"B02 residual at matched step {p['step']}",
          "Newton iteration", "Free residual L2 (solver units)",
          [(law, xy(select(newton, law=law, step=p["step"]), "iteration", "residual_solver_L2"))
           for law in ("P", "C", "S")], log_y=True)
    mesh = select(source(out, "mesh_refinement"), case="P01", law="E", endpoint="True", segment="1")
    chart(root, "mesh_refinement", "P01 elastic mesh refinement",
          "Cell diagonal [mm]", "Center deflection [mm]",
          [(family, sorted(xy(select(mesh, family=family), "diagonal_mm", "W_mm")))
           for family in ("MITC4", "CSDSG3")] +
          [("Kirchhoff", sorted(set(xy(select(mesh, family="MITC4"), "diagonal_mm", "ref_W_mm"))))])
    increments = select(source(out, "load_increment_refinement"), case="M01S",
                        family="MITC4", segment="4", status="accepted")
    chart(root, "load_increment_refinement", "M01S fixed path and loading increment refinement",
          "Subdivisions per segment", "Final axial reaction [N]",
          [(law, sorted(xy(select(increments, law=law), "subdivisions", "Fx_N"))) for law in ("P", "C", "S")])
    timings = source(out, "structural_timing_summary")
    for i, case in enumerate(("M01S", "B02")):
        selected = select(timings, case=case)
        for r in selected:
            r["index"] = str(("P", "C", "S").index(r["law"])+1)
        chart(root, f"structural_solve_time_{case.lower()}", f"{case} median total nonlinear time",
              "Material index", "Time [s]",
              [(law, xy(select(selected, law=law), "index", "nonlinear_total_s_median")) for law in ("P", "C", "S")])
    costs = source(out, "accuracy_vs_cost")
    for case, key, unit in (("M01S", "abs_error_Fx_N", "N"), ("B02", "abs_error_My_Nmm", "N mm")):
        selected = select(costs, case=case, segment="4", status="available")
        chart(root, f"accuracy_vs_cost_{case.lower()}", f"{case} final response accuracy vs cost",
              "Median nonlinear time [s]", f"Absolute error vs matched P128 [{unit}]",
              [(law, sorted(xy(select(selected, law=law), "median_total_s", key))) for law in ("P", "C", "S")],
              log_y=True)


if __name__ == "__main__":
    figures(Path(sys.argv[1]))
