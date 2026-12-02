"""Reproduce the C01b vector figures directly from the portable numerical tables."""
import json
from pathlib import Path
import sys

from scripts.task06b.plot import chart, select, source


def vector(row, key, i):
    return json.loads(row[key])[i]


def pressure_map(root, rows):
    width, height, margin, scale = 570, 505, 62, 18.
    peak = max(float(r["pressure_MPa"]) for r in rows)
    colors = ("#e0e9f1", "#a9c7e0", "#6a9ec5", "#2876ac", "#17517c", "#08354f")
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        f'<rect width="{width}" height="{height}" fill="white"/>',
        '<g font-family="sans-serif" font-size="12" fill="#172c3c">',
        '<text x="285" y="33" text-anchor="middle" font-size="18" font-weight="600">E02 contact pressure at 150 N</text>',
        f'<rect x="{margin}" y="{margin}" width="{20*scale}" height="{20*scale}" fill="#f8fbfd" stroke="#60717d"/>',
    ]
    for i in (0, 5, 10, 15, 20):
        x, y = margin+i*scale, margin+(20-i)*scale
        svg.append(f'<path d="M{x} {margin}v{20*scale}M{margin} {y}h{20*scale}" stroke="#dce5eb"/>')
        svg.append(f'<text x="{x}" y="441" text-anchor="middle">{i}</text>')
        svg.append(f'<text x="54" y="{y+4}" text-anchor="end">{i}</text>')
    for row in rows:
        x = margin+scale*float(row["x_mm"])
        y = margin+scale*(20-float(row["y_mm"]))
        p = float(row["pressure_MPa"])
        color = colors[min(5, 1+int(5*p/peak))] if p > 0 else colors[0]
        svg.append(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="5" fill="{color}" stroke="#526778" stroke-width=".4"/>')
    svg.extend([
        '<text x="242" y="463" text-anchor="middle">x [mm]</text>',
        '<text x="24" y="242" text-anchor="middle" transform="rotate(-90 24 242)">y [mm]</text>',
        '<text x="440" y="105" font-weight="600">Pressure [MPa]</text>',
    ])
    for i, color in enumerate(colors):
        y = 124+i*27
        label = "0 (open)" if i == 0 else f"{(i-1)*peak/5:.2f}–{i*peak/5:.2f}"
        svg.append(f'<circle cx="447" cy="{y}" r="5" fill="{color}" stroke="#526778" stroke-width=".4"/>')
        svg.append(f'<text x="461" y="{y+4}">{label}</text>')
    svg.extend(['<text x="242" y="485" text-anchor="middle">Fixed segmentation quadrature samples</text>', "</g>", "</svg>"])
    (root / "flexible_pressure_samples.svg").write_text("\n".join(svg)+"\n", encoding="utf-8", newline="\n")


def figures(out):
    root = out / "figures"
    root.mkdir(exist_ok=True)
    normal = select(source(out, "normal_contact_comparison"), environment="G")
    chart(root, "normal_force_gap", "N01 normal contact activation", "Physical face gap [mm]",
          "Contact normal force [N]", [
              (label, [(vector(r, "gap_range_mm", 0), vector(r, "contact_upper", 2))
                       for r in select(normal, case=case)])
              for label, case in (("CSDSG3", "n01_full_tri"), ("MITC4", "n01_full_quad"))])
    friction = select(source(out, "friction_cycle_comparison"), case="f01_cycle_quad")
    chart(root, "tangential_force_motion", "F01 Coulomb response", "Relative face displacement x [mm]",
          "Upper shell contact force x [N]", [("MITC4 measured", [
            (vector(r, "relative_x_range_mm", 0), vector(r, "contact_upper", 0)) for r in friction]),
            ("Coulomb reference", [(vector(r, "relative_x_range_mm", 0), vector(r, "reference_upper", 0))
                                   for r in friction])])
    chart(root, "friction_reversal_recontact", "F01 reversal, opening and recontact", "Accepted step",
          "Force [N]", [(label, [(float(r["step"]), vector(r, "contact_upper", axis)) for r in friction])
                        for label, axis in (("Normal", 2), ("Tangential x", 0))])
    chart(root, "eccentric_moments", "F01 eccentric moment and friction force", "Upper shell force x [N]",
          "Direct contact moment y [N mm]", [
              (side.capitalize(), [(vector(r, "contact_upper", 0), vector(r, f"contact_{side}", 4))
                                   for r in friction]) for side in ("lower", "upper")])
    flexible = source(out, "flexible_shell_contact")
    chart(root, "flexible_load_displacement", "E02 elastic plate with progressive contact", "Downward center deflection [mm]",
          "Applied load [N]", [(label, [(-float(r[k]), -vector(r, "load_N", 2)) for r in flexible])
                               for label, k in (("Native", "center_w_mm"), ("Discrete", "discrete_w_mm"),
                                                ("Open shell", "independent_open_w_mm"))])
    pressure_map(root, select(source(out, "contact_pressure_samples"), case="e02_flexible", step="6"))


if __name__ == "__main__":
    figures(Path(sys.argv[1]))
