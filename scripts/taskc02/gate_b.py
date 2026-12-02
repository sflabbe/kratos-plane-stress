"""Separate discrete contact consistency from integration and mesh error."""
from collections import defaultdict
import json
from pathlib import Path
import sys

import numpy as np

from scripts.taskc01b.campaign import GALLERY, GALLERY_MODERN, PYTHON, json_file
from scripts.taskc01b.generate import case, grid, make, subpart
from scripts.taskc01b.reference import quadrature
from scripts.taskc02.gate_a import FAMILIES, canonical, simple_state, write_tables
from scripts.taskc02.oracle import Contact, METRICS, counts, maxabs, rhs_and_tangent_scaled


def clip_active(polygon, direction, boundary):
    remaining = []
    for a, b in zip(polygon, np.roll(polygon, -1, axis=0)):
        ga, gb = a @ direction-boundary, b @ direction-boundary
        if (ga < 0.) != (gb < 0.):
            remaining.append(a+(b-a)*ga/(ga-gb))
        if gb < 0.:
            remaining.append(b)
    return np.asarray(remaining, dtype=float).reshape(-1, 2)


def direct_pressure(xyw, direction, boundary, slope, kn):
    if not len(xyw):
        return (0., 0., np.zeros(2))
    signed = (xyw[:, :2] @ direction-boundary)*slope
    weighted_pressure = np.maximum(0., -kn*signed)*xyw[:, 2]
    return (float(xyw[signed < 0., 2].sum()), float(weighted_pressure.sum()),
            weighted_pressure @ xyw[:, :2])


def checks(tables):
    rect = canonical(4, 4)[1]
    direction = np.array([1., 0.])
    area_width, kn, slope = 10., 2., .016
    for length in (.005, .125, 1., 5., 8., 10.):
        polygon = clip_active(rect, direction, length)
        a, f, m = direct_pressure(quadrature(polygon, 3), direction, length, slope, kn)
        force = area_width*kn*slope*length**2/2
        moment = force*np.array([length/3, 5.])
        err = max(abs(a-area_width*length), abs(f-force), maxabs(m-moment))
        tables["analytical_active_region_checks"].append(dict(active_width_mm=length, active_area_mm2=a,
            closed_form_area_mm2=area_width*length, normal_force_N=f, closed_form_normal_N=force,
            first_moment_Nmm=m.tolist(), closed_form_first_moment_Nmm=moment.tolist(),
            center_of_pressure_mm=(m/f).tolist(), absolute_error=maxabs(err),
            status="PASS" if err/max(1., a, f, maxabs(moment)) <= METRICS["analytical_strip_relative"] else "FAIL"))


def affine_q(f, direction, boundary, slope):
    q = simple_state(f, [0., 0., 0.])
    q[:f.ns, 2] = slope*(f.reference.slave @ direction-boundary)-f.reference.g0
    return q


def sweep(tables):
    from scripts.taskc02.native import Fixture

    for ns, nm in FAMILIES:
        s, m = canonical(ns, nm)
        f = Fixture(s + [.7, .45], m, penalties=(2., 0., 0.))
        template = f"{ns}/{nm}"
        direction, slope = np.array([1., .42]), .016
        polygon = f.reference.polygon
        vertices = polygon @ direction
        span = float(np.ptp(vertices))
        boundaries = np.r_[np.linspace(min(vertices)-span*.03, max(vertices)+span*.03, 35),
                           min(vertices)+span*.0005, min(vertices)+span*.006, min(vertices)+span*.02]
        for boundary in sorted(boundaries):
            q = affine_q(f, direction, boundary, slope)
            f.assign(q)
            r, k = f.response()
            d = f.reference.evaluate(q)
            active = clip_active(polygon, direction, boundary)
            active_points = quadrature(active, 4)
            exact = Contact(f.reference.slave, m, f.thickness, sum(f.thickness)/2+f.reference.g0,
                            f.penalties, active_points)
            r_exact = exact.evaluate(q)
            area, force, moment = direct_pressure(active_points, direction, boundary, slope, f.penalties[0])
            da, df, dm = direct_pressure(f.raw, direction, boundary, slope, f.penalties[0])
            actual_force = r.reshape(-1, 6)[:ns, 2].sum()
            actual_stiffness = k.reshape(ns+nm, 6, ns+nm, 6)[:ns, 2, :ns, 2].sum()
            _, ks = rhs_and_tangent_scaled(r, k, 10.)
            _, kes = rhs_and_tangent_scaled(r_exact["rhs"], r_exact["lhs"], 10.)
            cov = maxabs(d["rhs"]-r)
            row = dict(template=template, cut_mm=float(boundary), gap_at_origin_mm=-slope*boundary,
                exact_contact_area_mm2=area, estimated_contact_area_mm2=da, overlap_mm2=f.reference.area,
                active_area_fraction=area/f.reference.area, native_active_points=counts(d)[1],
                minimum_sample_gap_distance_mm=min(abs(d["gap"])), exact_normal_force_N=force,
                discrete_normal_force_N=actual_force, force_error_N=actual_force-force,
                normal_force_relative_error=(actual_force-force)/force if force >= .01 else None,
                exact_normal_tangent_N_per_mm=f.penalties[0]*area, native_normal_tangent_N_per_mm=actual_stiffness,
                discrete_rhs_match_N=cov, generalized_rhs_error=maxabs(r-r_exact["rhs"]),
                generalized_scaled_tangent_error_N_per_mm=maxabs(ks-kes),
                status="PASS" if cov <= 1e-5 and abs(actual_force-df) <= 1e-5 else "FAIL")
            tables["active_boundary_sweep"].append(row)
            tables["pressure_moment_comparison"].append(dict(template=template, cut_mm=boundary,
                maximum_active_fraction=area/f.reference.area,
                exact_pressure_first_moment_Nmm=moment.tolist(), discrete_pressure_first_moment_Nmm=dm.tolist(),
                pressure_moment_error_Nmm=maxabs(dm-moment),
                exact_center_of_pressure_mm=(moment/force).tolist() if force > 1e-10 else None,
                discrete_center_of_pressure_mm=(dm/df).tolist() if df > 1e-10 else None))
            if .01 < area/f.reference.area < .99:
                # The whole-overlap Gauss rule sees the same moving boundary on every level.
                for order in (3, 6, 12, 24, 48):
                    points = quadrature(polygon, order)
                    ra, rf, rm = direct_pressure(points, direction, boundary, slope, f.penalties[0])
                    tables["quadrature_refinement"].append(dict(template=template, case="affine_frictionless",
                        cut_mm=boundary, area_fraction=area/f.reference.area, order=order, samples=len(points),
                        active_area_error_mm2=ra-area, normal_force_error_N=rf-force,
                        first_moment_error_Nmm=maxabs(rm-moment),
                        tangent_error_N_per_mm=f.penalties[0]*(ra-area)))
        # Compare the native force and stiffness on both sides of an individual sample activation.
        ordered = np.sort(f.raw[:, :2] @ direction)
        threshold = float(ordered[len(ordered)//2])
        for delta in (1e-5, 1e-7, 1e-9):
            a, b = [f.reference.evaluate(affine_q(f, direction, threshold+d, slope)) for d in (-delta, delta)]
            difference = abs(np.sum(a["rhs"].reshape(-1, 6)[:ns, 2]-b["rhs"].reshape(-1, 6)[:ns, 2]))
            tables["quadrature_refinement"].append(dict(template=template, case="near_sample_activation",
                cut_mm=threshold, boundary_perturbation_mm=delta, force_change_N=difference,
                active_points_before=counts(a)[1], active_points_after=counts(b)[1],
                stiffness_change_scaled_N_per_mm=maxabs(a["lhs"]-b["lhs"])))


FRICTION_PATH = ("uniform_stick", "uniform_slip", "varying_pressure", "mixed_and_rotating", "nonproportional_return")


def friction(tables):
    from scripts.taskc02.native import Fixture

    for ns, nm in FAMILIES:
        s, m = canonical(ns, nm)
        f = Fixture(s+[.7, .45], m)
        mesh_x, mesh_y = f.reference.slave.T
        qs = [simple_state(f, u) for u in ([.02, .006, -.17], [.226, .038, -.17], [.24, .12, -.18],
              [.11, .13, -.15], [.2, -.09, -.18])]
        qs[2][:ns, 2] += .017*mesh_y
        qs[3][:ns, 0] += .021*mesh_x
        qs[3][:ns, 1] -= .022*mesh_y
        qs[3][:ns, 2] += .022*mesh_y
        qs[4][:ns, 0] -= .016*mesh_x
        qs[4][:ns, 1] += .018*mesh_y
        qs[4][:ns, 2] += .018*mesh_y
        numerical_rules = {order: Contact(f.reference.slave, m, f.thickness, sum(f.thickness)/2+f.reference.g0,
                                          f.penalties, quadrature(f.reference.polygon, order))
                           for order in (4, 8, 16, 32, 64, 96)}
        for step, (label, q) in enumerate(zip(FRICTION_PATH, qs), 1):
            f.assign(q)
            r, k = f.response()
            same = f.reference.evaluate(q, commit=True)
            dense = {order: ref.evaluate(q, commit=True) for order, ref in numerical_rules.items()}
            for order, response in [(0, same), *dense.items()]:
                a = (r if not order else response["rhs"]).reshape(-1, 6)
                b = dense[96]["rhs"].reshape(-1, 6)
                _, ka = rhs_and_tangent_scaled(r, k if not order else response["lhs"], 10.)
                _, kb = rhs_and_tangent_scaled(r, dense[96]["lhs"], 10.)
                result, gold = a[:ns].sum(axis=0), b[:ns].sum(axis=0)
                match = max(maxabs(r-same["rhs"]), maxabs(k-same["lhs"]))
                tables["frictional_quadrature_checks"].append(dict(template=f"{ns}/{nm}", step=step, state=label,
                    order=order, rule="production" if not order else "independent_Duffy", numerical_reference_order=96,
                    branch_counts=counts(response), resultant_N=result[:3].tolist(), resultant_moment_Nmm=result[3:].tolist(),
                    normal_force_difference_N=result[2]-gold[2], tangential_force_difference_N=maxabs((result-gold)[:2]),
                    eccentric_moment_difference_Nmm=maxabs((result-gold)[3:]),
                    generalized_force_difference=maxabs(a-b), scaled_tangent_difference_N_per_mm=maxabs(ka-kb),
                    same_production_rule_match=match if not order else None,
                    status="PASS" if order or match <= 1e-5 else "FAIL"))
            f.finalize()


def plate_decks(root):
    template = json.loads((GALLERY / "normal_free_dofs/source/ProjectParameters.json").read_text())
    results = []
    for nx in (2, 4):
        points = np.linspace(0., 20., nx+1).tolist()
        plate = grid("quad", tuple(points), tuple(points))
        name = f"b_plate_{nx}x{nx}"
        data = make(case(name, "E02", plate, plate, separation=.653, thickness=(.8, .5),
                         structure="plate", penalty=(200., 0., 0.), steps=[dict(load=float(force))
                         for force in (2, 8, 25, 60, 100, 150)],
                         expectation="Clamped plate with a center point load. The lower plate is fully supported."),
                    template, root)
        boundary = [i for i in data["upper_nodes"] if any(x in (0., 20.) for x in data["nodes"][i][:2])]
        original = [i for i in data["upper_nodes"] if i != data["center"]]
        target = root / name
        mesh = target / "Mesh.mdpa"
        mesh.write_text(mesh.read_text().replace(subpart("SlaveBoundary", original),
                                                subpart("SlaveBoundary", boundary)), newline="\n")
        pp = target / "ProjectParameters.json"
        project = json.loads(pp.read_text())
        data["pairs"] = list(zip(range(nx*nx+1, 2*nx*nx+1), range(1, nx*nx+1)))
        project["processes"]["auxiliar_process_list"][0]["Parameters"]["pairs"] = data["pairs"]
        json_file(pp, project)
        json_file(target / "Case.json", data)
        results.append(target)
    return results


def launch(campaign):
    from scripts.taskc02.run import DECKS, module

    out = campaign.out / "C02-B"
    out.mkdir(exist_ok=True)
    module(campaign, "gate_B_patch_quadrature", "scripts.taskc02.gate_b", "patch", out, campaign.work)
    base = campaign.stage(GALLERY_MODERN / "e02_flexible", "B_c01b_flexible")
    historical_defs = GALLERY_MODERN.parents[2] / "results/modern_shell_contact/benchmark_definitions.json"
    module(campaign, "gate_B_C01b_elastic_observe", "scripts.taskc01b.observe",
           historical_defs, "e02_flexible", campaign.work / "B_c01b_flexible.json", cwd=base)
    for source in plate_decks(DECKS):
        target = campaign.stage(source, source.name)
        module(campaign, "gate_B_"+source.name, "scripts.taskc02.plate", campaign.work / (source.name+".json"), cwd=target)
    module(campaign, "gate_B_collect", "scripts.taskc02.gate_b", "collect", out, campaign.work)


def update_flexible(out, work):
    historical = json.loads((work / "B_c01b_flexible.json").read_text())
    rows = []
    for r in historical["responses"]:
        rows.append(dict(step=r["step"], load_N=-r["load_N"][2], native_contact_N=r["contact_upper"][2],
            matched_discrete_contact_N=r["discrete_contact_N"], refined_equilibrium_contact_N=r[
                "independent_dense_contact_N"], native_w_mm=r["center_w_mm"],
            refined_equilibrium_w_mm=r["independent_dense_w_mm"], matched_discrete_error_N=r[
                "matched_contact_force_error_N"], active_points=r["active_points"]))
    meshes = []
    for n in (2, 4):
        results = json.loads((work / f"b_plate_{n}x{n}.json").read_text())
        meshes.extend(dict(mesh=f"{n}x{n}", **r) for r in results["rows"])
        if n == 2:
            for dst, src in zip(rows, results["rows"], strict=True):
                dst.update(fixed_configuration_dense_contact_N=src["fixed_configuration_dense_contact_N"],
                    fixed_configuration_difference_N=src["fixed_configuration_dense_contact_N"]-dst["native_contact_N"],
                    matching_pair_only_force_error_N=src["native_contact_N"]-dst["native_contact_N"])
    write_tables(out, dict(flexible_shell_quadrature=rows, flexible_shell_mesh_refinement=meshes))
    summary = json.loads((out / "summary.json").read_text())
    if max(abs(r["matching_pair_only_force_error_N"]) for r in rows) > 1e-5 or any(not r["accepted"] for r in meshes):
        summary["status"] = "FAIL"
    summary.update(flexible_steps=len(rows), mesh_rows=len(meshes),
                   final_fixed_configuration_error_N=rows[-1]["fixed_configuration_difference_N"],
                   final_refined_equilibrium_force_error_N=rows[-1]["refined_equilibrium_contact_N"]-rows[-1]["native_contact_N"])
    json_file(out / "summary.json", summary)


def spatial_pressure(out, work):
    rows = []
    for nx in (2, 4):
        data = json.loads((work / f"B_pressure_{nx}x{nx}.json").read_text())
        rows.extend(dict(mesh=f"{nx}x{nx}", **r) for r in data["pressure"])
        for result in data["rows"]:
            step_pressure = [r for r in data["pressure"] if r["step"] == result["step"]]
            assert abs(sum(r["raw_weight_mm2"] for r in step_pressure)-400.) <= 1e-8
            assert abs(sum(r["raw_weight_mm2"]*r["pressure_MPa"] for r in step_pressure)
                       -result["native_contact_N"]) <= 1e-5
    write_tables(out, dict(flexible_shell_pressure_samples=rows))


if __name__ == "__main__":
    phase, folder, work_folder = sys.argv[1:]
    out = Path(folder)
    if phase == "collect":
        update_flexible(out, Path(work_folder))
    elif phase == "pressure":
        spatial_pressure(out, Path(work_folder))
    else:
        tables = defaultdict(list)
        checks(tables)
        sweep(tables)
        friction(tables)
        write_tables(out, tables)
        failed = {name: sum(row.get("status", "PASS") != "PASS" for row in rows) for name, rows in tables.items()}
        json_file(out / "summary.json", dict(gate="C02-B",
            status="FAIL" if any(failed.values()) else "PASS WITH DOCUMENTED LIMITATIONS",
            rows={k: len(v) for k, v in tables.items()}, failed_rows=failed,
            max_affine_force_error_N=max(abs(r["force_error_N"]) for r in tables["active_boundary_sweep"]),
            max_affine_pressure_first_moment_error_Nmm=max(
                r["pressure_moment_error_Nmm"] for r in tables["pressure_moment_comparison"])))
        if any(failed.values()):
            raise SystemExit(1)
