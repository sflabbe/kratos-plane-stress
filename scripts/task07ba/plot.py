"""Reproduce the section-design SVGs with the Task 06b chart style."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from scripts.task06b.plot import chart, select, source, xy
from .shear import PROFILES, profile

LABELS = ("exx", "eyy", "gxy", "h kxx", "h kyy", "h kxy", "gyz", "gxz")


def tangent_map(out, entries):
    blocks = [np.array(json.loads(select(entries, model=model, case="asymmetric")[0]["scaled_tangent"])) / 1000
              for model in PROFILES]
    bound = max(float(np.max(abs(block))) for block in blocks)
    colors = ((186, 72, 39), (21, 86, 145))
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="420" viewBox="0 0 1040 420">',
           '<rect width="1040" height="420" fill="white"/>',
           '<g font-family="sans-serif" fill="#172c3c" text-anchor="middle" font-size="12">',
           '<text x="520" y="28" font-size="19">Full scaled section tangent on the asymmetric plastic branch</text>',
           '<text x="520" y="399">Entries in kN/mm. Orange is negative and blue is positive. Shared magnitude scale.</text>']
    for panel, (model, block) in enumerate(zip(PROFILES, blocks)):
        left, top, cell = 47 + 344 * panel, 94, 37
        svg.append(f'<text x="{left + 4*cell}" y="57" font-size="16">Model {model}</text>')
        for i, label in enumerate(LABELS):
            x, y = left + (i + .5) * cell, top + (i + .5) * cell
            svg.append(f'<text x="{x}" y="86">{label}</text>')
            svg.append(f'<text x="{left - 6}" y="{y + 4}" text-anchor="end">{label}</text>')
        for (i, j), value in np.ndenumerate(block):
            x, y = left + j * cell, top + i * cell
            color = colors[int(value >= 0)]
            factor = math.sqrt(abs(value) / bound)
            fill = ",".join(str(round(255 + factor * (level - 255))) for level in color)
            ink = "#fff" if factor > .63 else "#172c3c"
            number = f"{value:.2g}" if abs(value) >= .005 else "0"
            svg.append(f'<rect x="{x}" y="{y}" width="{cell}" height="{cell}" fill="rgb({fill})" stroke="#dce5eb"/>')
            svg.append(f'<text x="{x + cell/2}" y="{y + cell/2 + 4}" fill="{ink}">{number}</text>')
        for split in (3, 6):
            x, y = left + cell * split, top + cell * split
            svg.append(f'<path d="M{x} {top}v{8*cell}M{left} {y}h{8*cell}" stroke="#728694" fill="none"/>')
    svg += ["</g>", "</svg>"]
    (out / "section_tangent_coupling.svg").write_text("\n".join(svg) + "\n", encoding="utf-8", newline="\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out
    figs = out / "figures"
    figs.mkdir(exist_ok=True)
    xi = np.linspace(-1., 1., 121)
    chart(figs, "shear_profiles", "Through-thickness shear strain profiles",
          "Normalized thickness coordinate", "Local / generalized shear strain",
          [(m, list(zip(xi, profile(m, xi)))) for m in PROFILES])
    pure = source(out, "analytical_pure_shear")
    chart(figs, "pure_shear", "Virgin monotonic S235 shear response", "Generalized shear strain",
          "Generalized shear force (N/mm)", [(m, xy(select(pure, model=m), "gamma", "q")) for m in PROFILES])
    chart(figs, "progressive_yield", "Location of the pure-shear plastic front", "Generalized shear strain",
          "Fraction of thickness yielded", [(m, xy(select(pure, model=m), "gamma", "plastic_thickness_fraction"))
                                           for m in PROFILES])
    chart(figs, "direct_and_generalized", "Direct stress integral and conjugate force", "Generalized shear strain",
          "Shear force per width (N/mm)", [(f"{m} {label}", xy(select(pure, model=m), "gamma", variable))
          for m in PROFILES for label, variable in (("generalized", "q"), ("direct", "direct"))])
    quad = select(source(out, "thickness_quadrature_refinement"), model="P", gamma="0.0024")
    chart(figs, "thickness_quadrature", "Parabolic profile quadrature near a moving yield front", "Simpson layer count",
          "Absolute relative force error", [(policy, [(float(r["layers"]), abs(float(r["q"]) / float(r["continuous_q"]) - 1))
          for r in select(quad, policy=policy)]) for policy in ("continuous", "discrete")], log_y=True)
    scale = select(source(out, "stabilization_scale_comparison"), mode="strain", target="0.005")
    chart(figs, "stenberg_factor", "Stenberg numerical factor", "Maximum reference edge / thickness",
          "Stiffness multiplier eta", [("eta", xy(select(scale, model="P", approach="S1"), "ratio", "eta"))], log_y=True)
    chart(figs, "first_yield_vs_size", "First yield with the size-dependent layer map", "Maximum reference edge / thickness",
          "First-yield generalized strain", [(m, xy(select(scale, model=m, approach="S1"), "ratio", "first_gamma"))
                                             for m in PROFILES])
    chart(figs, "capacity_vs_size", "Generalized shear capacity with the size-dependent layer map", "Maximum reference edge / thickness",
          "Limiting force (N/mm)", [(m, xy(select(scale, model=m, approach="S1"), "ratio", "capacity")) for m in PROFILES])
    mixed = source(out, "mixed_layer_history")
    chart(figs, "mixed_plasticity", "Layer histories at the asymmetric plastic target", "Thickness coordinate z (mm)",
          "Equivalent plastic strain", [(m, xy(select(mixed, model=m, case="asymmetric", step="2"), "z", "alpha"))
                                        for m in (*PROFILES, "S")])
    tangent_map(figs, source(out, "section_tangent_matrices"))
    plate = select(source(out, "elastic_plate_controls"), thickness="0.1")
    chart(figs, "thin_plate_controls", "Thin P01 control without changing the shell elements", "Cells per side",
          "Center deflection / Mindlin reference", [
              (f"{e} {mode}", [(float(r["cells_per_side"]), 1 + float(r["deviation"]))
                                for r in select(plate, element=e, mode=mode)])
              for e in ("CSDSG3", "MITC4") for mode in ("stock", "cancel_eta")])
    print(f"Generated {len(list(figs.glob('*.svg')))} SVG figures")


if __name__ == "__main__":
    main()
