"""Summarize results/projected_qualification CSVs for the findings document."""
import csv
import json
from pathlib import Path

R = Path(__file__).resolve().parents[1] / "results" / "projected_qualification"


def load(name):
    with (R / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


stress = load("stress_comparison.csv")
tangent = load("tangent_comparison.csv")


def worst(rows, key):
    return max(rows, key=lambda r: float(r[key]))


for key in ("err_projected_mpa", "err_constrained_mpa", "err_constrained_vs_3d_mpa",
            "err_projected_vs_3d_mpa", "yield_residual", "flow_residual", "alpha_error"):
    w = worst(stress, key)
    print(f"worst {key}: {float(w[key]):.6g} at {w['case']} inc {w['increment']}")
sub = [r for r in stress if int(r["substeps"]) > 1]
print("substepped increments:", len(sub), "max substeps:", max(int(r["substeps"]) for r in stress),
      "max return iters:", max(int(r["return_iters"]) for r in stress),
      "fallback rows:", sum(1 for r in stress if int(r["tangent_fallback"]) != 0))
print("substep cases:", sorted({f"{r['case']}:{r['increment']}" for r in sub}))
print("cases:", sorted({r["case"] for r in stress}), "rows:", len(stress))
print("worst ps_residual:", max(float(r["ps_residual"]) for r in stress),
      "worst yield_residual var:", max(float(r["yield_residual_var"]) for r in stress),
      "worst |sigma_zz| 3D ref:", max(abs(float(r["sigma_zz_reference"])) for r in stress))
print()
states = sorted({r["state"] for r in tangent})
for s in states:
    rows = [r for r in tangent if r["state"] == s]
    best = min(rows, key=lambda r: float(r["rel_frobenius"]))
    print(f"{s:26s} best relFrob={float(best['rel_frobenius']):.3g} at h={best['h']}, "
          f"continuum={float(best['continuum_rel_frobenius']):.3g}, "
          f"max asym={max(float(r['asymmetry']) for r in rows):.3g}, "
          f"err@h=1e-10={float(next(r for r in rows if r['h']=='1e-10')['rel_frobenius']):.3g}, "
          f"err@h=1e-5={float(next(r for r in rows if r['h']=='1e-05')['rel_frobenius']):.3g}")
print()
meta = json.loads((R / "metadata.json").read_text(encoding="utf-8"))
print("kratos:", meta["kratos_version"])
print("python:", meta["python"].split()[0], "platform:", meta["platform"])
print("elements:", meta["shell_audit"]["elements"])
print("wrapper:", meta["shell_audit"]["wrapper"])
print("laws:", {k: v for k, v in meta["shell_audit"].items() if k.startswith("law_")})
print("interfaces:", {k: v for k, v in meta["shell_audit"].items() if k.startswith("interface_")})
