"""Generate the portable figures from the archived C02 tables."""
from ast import literal_eval
from pathlib import Path
import sys

from scripts.task06b.plot import chart, select, source


def figures(root):
    a, b, c = (root / f"C02-{gate}" for gate in "ABC")
    out = root / "figures"
    out.mkdir(exist_ok=True)
    friction = [r for r in select(source(a, "friction_history_checks"), template="4/4")
                if r.get("accepted") == "True" and r["tangent_MPa"]]
    chart(out, "nonproportional_friction", "C02-A nonproportional friction",
          "Tangential traction x [MPa]", "Tangential traction y [MPa]",
          [("Accepted traction path", [tuple(literal_eval(r["tangent_MPa"])) for r in friction])])
    target = select(source(a, "friction_history_checks"), template="4/4")
    held = [r for r in target if r["state"] in ("reversal", "pressure_increase_to_stick", "pressure_decrease")]
    chart(out, "pressure_dependent_friction", "C02-A pressure changes at fixed tangential target",
          "Normal pressure [MPa]", "Tangential magnitude [MPa]", [
              ("Native-matched traction", [(float(r["pressure_MPa"]), sum(
                  v*v for v in literal_eval(r["tangent_MPa"]))**.5) for r in held]),
              ("Coulomb cap", [(float(r["pressure_MPa"]), float(r["cap_MPa"])) for r in held])])
    sweep = select(source(b, "active_boundary_sweep"), template="4/4")
    chart(out, "active_boundary_sweep", "C02-B active region and fixed samples", "Boundary cut [mm]",
          "Active area [mm²]", [(label, [(float(r["cut_mm"]), float(r[key])) for r in sweep])
          for label, key in (("Analytical clipping", "exact_contact_area_mm2"),
                             ("Fixed quadrature", "estimated_contact_area_mm2"))])
    for key, native_key, y, filename in [
        ("exact_normal_force_N", "discrete_normal_force_N", "Normal force [N]", "force_vs_gap"),
        ("exact_normal_tangent_N_per_mm", "native_normal_tangent_N_per_mm",
         "Normal tangent [N/mm]", "tangent_vs_gap"),
    ]:
        chart(out, filename, "C02-B affine gap", "Gap at reference origin [mm]", y,
              [(label, sorted((float(r["gap_at_origin_mm"]), float(r[field])) for r in sweep))
               for label, field in (("Analytical clipping", key), ("Production quadrature", native_key))])
    all_sweeps = source(b, "active_boundary_sweep")
    chart(out, "quadrature_error_active_size", "C02-B force error by active-region size",
          "Exact active area / overlap area", "Absolute normal force error [N]",
          [(pair, sorted((float(r["active_area_fraction"]), abs(float(r["force_error_N"])))
                         for r in select(all_sweeps, template=pair))) for pair in ("3/3", "3/4", "4/3", "4/4")])
    rule = select(source(b, "quadrature_refinement"), template="4/4", case="affine_frictionless")
    close = min(rule, key=lambda r: abs(float(r["area_fraction"])-.5))
    levels = select(rule, cut_mm=close["cut_mm"])
    chart(out, "pressure_first_moment_convergence", "C02-B pressure first-moment convergence",
          "Independent Duffy rule order", "Absolute first-moment error [N mm]",
          [("Fixed half-active field", [(float(r["order"]), float(r["first_moment_error_Nmm"])) for r in levels])],
          log_y=True)
    trace = source(c, "finalization_call_trace")
    fail = max(int(r["step"]) for r in trace if r["case"] == "combined_projected")
    labels = [("Solve returns", "SolveSolutionStep_return"), ("Finalizes", "stage_FinalizeSolutionStep_return"),
              ("Process callback", "process_ExecuteFinalizeSolutionStep"), ("Output", "output_PrintOutput")]
    paths = []
    for mode in ("standard", "guarded"):
        observed = {r["event"] for r in trace if r["case"] == "combined_projected"
                    and int(r["step"]) == fail and r["mode"] == mode}
        paths.append((mode.capitalize(), [(float(i), float(event in observed))
                                          for i, (_, event) in enumerate(labels, 1)]))
    chart(out, "failed_step_lifecycle", "C02-C callbacks after a real failed Newton solve",
          "1 Solve return · 2 Finalize · 3 Process finalization · 4 Output", "Callback invoked",
          paths)


if __name__ == "__main__":
    figures(Path(sys.argv[1]))
