"""Generate the standalone C01b input gallery and its case definitions."""
import argparse
from copy import deepcopy
from itertools import product

from scripts.taskc01b.campaign import GALLERY, GALLERY_MODERN, json_file

ELEMENT = {"tri": "CSDSG3ThickShellLinearElement3D3N", "quad": "MITCThickShellElement3D4N"}
ELASTIC = "LinearElasticPlaneStress2DLaw"
LAWS = {"projected": "PlaneStressJ2ProjectedLaw", "constrained": "PlaneStressJ2ElastoPlasticLaw"}
ZERO = [0., 0., 0.]
MAIN = (GALLERY / "normal_full_overlap/source/MainKratos.py").read_text(encoding="utf-8")
if "import KratosMultiphysics.ShellConstitutiveLawsApplication" not in MAIN:
    MAIN = MAIN.replace("import KratosMultiphysics.ShellContactApplication",
                        "import KratosMultiphysics.ShellContactApplication\n"
                        "import KratosMultiphysics.ShellConstitutiveLawsApplication")


def grid(kind, xs=(0., 10.), ys=(0., 10.), diagonal=0):
    return dict(kind=kind, xs=xs, ys=ys, diagonal=diagonal)


def patch_step(z=0., x=0., **settings):
    return dict(slave_u=[x, 0., z], **settings)


def case(name, group, master, slave, *, separation=3.05, thickness=(2., 4.),
         penalty=(2., 0., 0.), steps=None, swap=False, structure=None, law=ELASTIC, expectation=""):
    return dict(name=name, group=group, lower=master, upper=slave, separation=separation,
                thickness=thickness, penalty=penalty, steps=steps or [patch_step(), patch_step(-.1)],
                swap=swap, structure=structure, law=law, expectation=expectation)


def definitions():
    cases = []
    for kind in ELEMENT:
        cases.append(case(f"n01_full_{kind}", "N01", grid(kind), grid(kind),
                          steps=[patch_step(), patch_step(-.04), patch_step(-.05), patch_step(-.1)],
                          expectation="100 mm². The final physical gap is −0.05 mm, pressure 0.1 MPa, force 10 N."))
        sequence = [(0., 0.), (-.15, 0.), (-.15, .01), (-.15, .10), (-.15, .15),
                    (-.15, -.02), (0., -.02), (.02, -.04), (-.15, -.04), (-.125, -.02)]
        cases.append(case(f"f01_cycle_{kind}", "F01", grid(kind), grid(kind),
                          penalty=(2., 1., .3), steps=[patch_step(z, x) for z, x in sequence],
                          expectation="20 N at full compression, 1 N in first stick and 6 N at the first slip cap. "
                                      "The signed force at each face acts at offsets 1 and 2 mm."))
        cases.append(case(f"e01_free_{kind}", "E01", grid(kind), grid(kind), separation=2.95,
                          structure="free_patch", steps=[dict(load=5.*i) for i in range(1, 5)],
                          expectation="Four free slave vertical translations. The uniform solution is "
                                      "w = 0.05 − F/200 mm. The final support reaction is 20 N."))
    for name, lower, upper in [
        ("opposed_tri", grid("tri"), grid("tri", (5., 15.), diagonal=1)),
        ("nonmatching_tri", grid("tri", (0., 4., 10.)), grid("tri", (5., 15.), (0., 4., 10.), 1)),
        ("nonmatching_quad", grid("quad", (0., 6., 10.)), grid("quad", (5., 15.), (0., 4., 10.))),
        ("tri_slave", grid("quad", (0., 6., 10.)), grid("tri", (5., 15.), diagonal=1)),
    ]:
        cases.append(case("n02_" + name, "N02", lower, upper,
                          expectation="The rectangle intersection is 50 mm². The final force is 5 N "
                                      "at pressure 0.1 MPa. Pair overlap and nodal forces are integrated independently."))
        if name == "tri_slave":
            cases.append(case("n02_quad_slave_swapped", "N02", lower, upper, swap=True,
                              expectation="Same two physical bodies and loading as the TRI3-slave case, with "
                                          "master and slave exchanged. The normal is −z and the area is 50 mm²."))
    for lower, upper in product(ELEMENT, repeat=2):
        cases.append(case(f"n02_disjoint_{lower}_{upper}", "N02", grid(lower), grid(upper, (11., 21.)),
                          expectation="A 1 mm in-plane clearance leaves zero area and zero force."))
    for name, thickness in [("equal", (3., 3.)), ("unequal_touching", (2.1, 4.))]:
        cases.append(case("n03_" + name, "N03", grid("quad"), grid("quad"), thickness=thickness,
                          steps=[patch_step(z) for z in (0., -.025, -.075, .025)],
                          expectation="Both reference midsurfaces remain 3.05 mm apart. Changing parent "
                                      "thickness moves the initial face gap from 0.05 mm to zero."))
    for label, gap in [("coincident", 0.), ("separated", .03)]:
        omega = [.001, -.002, .003]
        cases.append(case("r01_" + label, "R01", grid("quad"), grid("quad"), separation=3.+gap,
                          penalty=(2., 1., .4), steps=[
                              patch_step(rigid=omega),
                              patch_step(-.09, slave_r=[.001, 0., 0.]),
                              patch_step(-.09, master_r=[0., .002, 0.]),
                              patch_step(-.09, .002, slave_r=[.001, .002, .003],
                                         master_r=[-.001, .002, 0.]),
                              patch_step(-.09, slave_r=[0., 0., .004]),
                              patch_step(-.09, rigid=omega),
                              patch_step(-.09, slave_rigid=[.001, -.002, 0.]),
                              patch_step(.04, rigid=omega)],
                          expectation="A common infinitesimal motion gives zero relative face motion on "
                                      "coincident reference faces. At nonzero separation the relative term "
                                      "is omega × (gap n). Rotation about n contributes zero to theta × r."))
    plate = grid("quad", (0., 10., 20.), (0., 10., 20.))
    cases.append(case("e02_flexible", "E02", plate, plate, separation=.653, thickness=(.8, .5),
                      penalty=(200., 0., 0.), structure="plate",
                      steps=[dict(load=float(force)) for force in (2, 8, 25, 60, 100, 150)],
                      expectation="The clamped 20 × 20 mm plate has a loaded free center. The 0.003 mm "
                                  "gap produces onset followed by a nonuniform pressure field."))
    for name, law in LAWS.items():
        cases.append(case(f"e03_{name}", "E03", plate, plate, separation=.653, thickness=(.8, .5),
                          penalty=(200., 30., .3), structure="plate", law=law,
                          steps=[dict(load=float(f), extension=e) for f, e in
                                 [(2, 0.), (25, .003), (60, .009), (90, .017), (110, .024),
                                  (120, .030), (130, .0375), (140, .045), (120, .02)]],
                          expectation="The transverse load acts on a free center with a prescribed affine "
                                      "axial extension. Expect simultaneous contact, friction and yielding."))
    cases.append(case("stock_match_gap", "STOCK", grid("quad"), grid("quad"),
                      steps=[patch_step(-.025*i, stock_time=.25*i) for i in range(1, 5)],
                      expectation="Use the original stock A geometry and displacement commands. "
                                  "Final physical gap is −0.05 mm with a 10 N normal force."))
    cases.append(case("stock_match_friction", "STOCK", grid("quad"), grid("quad"), separation=3.,
                      penalty=(2., 1., .3), steps=[patch_step(-.025*i, stock_time=.25*i) for i in range(1, 5)]
                      + [patch_step(-.1, .05*i, stock_time=1.+.25*i) for i in range(1, 5)],
                      expectation="Use the original stock B physical geometry and displacement commands. "
                                  "Final normal and tangential force magnitudes are 20 N and 6 N."))
    return cases


def mesh_grid(spec, z, side, node_start, element_start):
    xs, ys = spec["xs"], spec["ys"]
    nodes = {node_start + j*len(xs) + i: (x, y, z)
             for j, y in enumerate(ys) for i, x in enumerate(xs)}
    elements = {}
    for j, i in product(range(len(ys)-1), range(len(xs)-1)):
        a = node_start + j*len(xs) + i
        b, c, d = a+1, a+len(xs)+1, a+len(xs)
        if spec["kind"] == "quad":
            faces = [(a, b, c, d)]
        elif spec["diagonal"]:
            faces = [(a, b, d), (b, c, d)]
        else:
            faces = [(a, b, c), (a, c, d)]
        for face in faces:
            elements[element_start+len(elements)] = (side, face if side == 1 else (face[0], *face[:0:-1]))
    return nodes, elements


def mdpa_block(name, rows, suffix=""):
    return f"Begin {name}{suffix}\n" + "".join(f"    {row}\n" for row in rows) + f"End {name}\n\n"


def subpart(name, nodes=(), elements=(), conditions=()):
    return mdpa_block("SubModelPart", [
        *mdpa_block("SubModelPartNodes", list(nodes)).strip().splitlines(),
        *mdpa_block("SubModelPartElements", list(elements)).strip().splitlines(),
        *mdpa_block("SubModelPartConditions", list(conditions)).strip().splitlines(),
    ], " " + name)


def assign(part, variable, values, time, flags=(True, True, True), load=False):
    params = dict(model_part_name=f"Structure.{part}", variable_name=variable,
                  interval=[time-.25, time+.25], value=values)
    if not load:
        params["constrained"] = flags
    return dict(python_module=("assign_vector_variable_to_conditions_process" if load
                               else "assign_vector_variable_process"),
                kratos_module="KratosMultiphysics", Parameters=params)


def shell_material(pid, part, thickness, law):
    props = dict(YOUNG_MODULUS=210000., POISSON_RATIO=.3, DENSITY=0.)
    if law != ELASTIC:
        props.update(YIELD_STRESS=235., SHELL_CL_ISOTROPIC_HARDENING_MODULUS=0.)
    return dict(properties_id=pid, model_part_name=f"Structure.{part}",
                Material=dict(constitutive_law=dict(name="ThicknessIntegratedIsotropicConstitutiveLaw",
                                                    thickness_integration_points=5),
                              Variables=dict(THICKNESS=thickness, DENSITY=0.)),
                sub_properties=[dict(properties_id=10+pid,
                                     Material=dict(constitutive_law=dict(name=law), Variables=props))])


def rigid_displacement(omega):
    a, b, c = omega
    return [f"({b})*z-({c})*y", f"({c})*x-({a})*z", f"({a})*y-({b})*x"]


def make(case_data, template, gallery):
    data = deepcopy(case_data)
    name = data["name"]
    parameters = deepcopy(template)
    parameters["problem_data"].update(problem_name=name, end_time=float(len(data["steps"])))
    parameters["solver_settings"]["time_stepping"]["time_step"] = 1.
    parameters["solver_settings"]["max_iteration"] = 35
    parameters["output_processes"] = {}
    process = parameters["processes"]
    constraints = process["constraints_process_list"] = []
    loads = process["loads_process_list"] = []
    lower, el_lower = mesh_grid(data["lower"], 0., 1, 1, 1)
    upper, el_upper = mesh_grid(data["upper"], data["separation"], 2, len(lower)+1, len(el_lower)+1)
    nodes = {**lower, **upper}
    elements = {**el_lower, **el_upper}
    pairs = list(product(el_lower, el_upper) if data["swap"] else product(el_upper, el_lower))
    pair_settings = process["auxiliar_process_list"][0]["Parameters"]
    pair_settings.update(first_condition_id=100, pairs=pairs)
    kn, kt, mu = data["penalty"]
    materials = [
        shell_material(1, "Master", data["thickness"][0], ELASTIC),
        shell_material(2, "Slave", data["thickness"][1], data["law"]),
        dict(properties_id=3, model_part_name="Structure.ContactProperties", Material=dict(
            Variables=dict(INITIAL_PENALTY=kn, SHELL_CONTACT_TANGENTIAL_PENALTY=kt, FRICTION_COEFFICIENT=mu))),
    ]
    mesh = mdpa_block("ModelPartData", [])
    for i in range(1, 5):
        mesh += mdpa_block("Properties", [], f" {i}")
    mesh += mdpa_block("Nodes", (" ".join(map(str, (i, *xyz))) for i, xyz in nodes.items()))
    for kind, element_type in ELEMENT.items():
        rows = [" ".join(map(str, (i, side, *conn))) for i, (side, conn) in elements.items()
                if len(conn) == (3 if kind == "tri" else 4)]
        if rows:
            mesh += mdpa_block("Elements", rows, " " + element_type)
    mesh += subpart("Master", lower, el_lower) + subpart("Slave", upper, el_upper)
    mesh += subpart("Shells", nodes, elements) + subpart("ContactProperties")
    structure = data["structure"]
    weights = {}
    center = None
    if structure == "free_patch":
        weights = dict.fromkeys(upper, 0.)
        for _, conn in el_upper.values():
            for node in conn:
                weights[node] += 1./len(conn)/len(el_upper)
    elif structure == "plate":
        center = next(i for i, (x, y, _) in upper.items() if x == y == 10.)
        mesh += subpart("SlaveBoundary", [i for i in upper if i != center])
        weights = {center: 1.}
    if weights:
        condition_ids = {node: i for i, node in enumerate(weights, 1)}
        mesh += mdpa_block("Conditions", [f"{i} 4 {node}" for node, i in condition_ids.items()],
                           " PointLoadCondition3D1N")
        for node, i in condition_ids.items():
            mesh += subpart(f"Load{i}", [node], conditions=[i])

    for t, step in enumerate(data["steps"], 1):
        su, sr = step.get("slave_u", ZERO).copy(), step.get("slave_r", ZERO)
        master_u, master_r = ZERO, step.get("master_r", ZERO)
        if "rigid" in step:
            master_r = step["rigid"]
            master_u = rigid_displacement(master_r)
        if "rigid" in step or "slave_rigid" in step:
            sr = step.get("rigid", step.get("slave_rigid"))
            su = [f"({a})+({b})" for a, b in zip(rigid_displacement(sr), su)]
        constraints.extend([assign("Master", "DISPLACEMENT", master_u, t),
                            assign("Master", "ROTATION", master_r, t)])
        if structure == "free_patch":
            constraints.extend([assign("Slave", "ROTATION", ZERO, t),
                                assign("Slave", "DISPLACEMENT", [0., 0., None], t, (True, True, False))])
        elif structure == "plate":
            su[0] = f"{step.get('extension', 0.)/20.}*x"
            constraints.extend([assign("Slave", "DISPLACEMENT", [*su[:2], None], t, (True, True, False)),
                                assign("SlaveBoundary", "DISPLACEMENT", [None, None, 0.],
                                       t, (False, False, True)),
                                assign("SlaveBoundary", "ROTATION", ZERO, t)])
        else:
            constraints.extend([assign("Slave", "DISPLACEMENT", su, t), assign("Slave", "ROTATION", sr, t)])
        for node, fraction in weights.items():
            loads.append(assign(f"Load{condition_ids[node]}", "POINT_LOAD",
                                [0., 0., -step["load"]*fraction], t, load=True))
    directory = gallery / name
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "Mesh.mdpa").write_text(mesh, encoding="utf-8", newline="\n")
    (directory / "MainKratos.py").write_text(MAIN, encoding="utf-8", newline="\n")
    json_file(directory / "StructuralMaterials.json", dict(properties=materials))
    json_file(directory / "ProjectParameters.json", parameters)
    (directory / "README.md").write_text(
        f"# C01b-{data['group']} {name}\n\n"
        f"{ELEMENT[data['lower']['kind']]} below {ELEMENT[data['upper']['kind']]} in N-mm units. "
        f"The reference midsurfaces are separated by {data['separation']:g} mm and parent thicknesses "
        f"are {data['thickness'][0]:g} and {data['thickness'][1]:g} mm. "
        f"The reference contact normal is {'−z' if data['swap'] else '+z'}. "
        f"Normal and tangential penalties are {kn:g} and {kt:g} N/mm³ with friction coefficient {mu:g}. "
        f"The upper shell uses {data['law']} with five through-thickness points.\n\n"
        f"{data['expectation']}\n\n"
        "Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. "
        "The four input files are self-contained within that environment.\n", encoding="utf-8")
    return dict(**data, nodes=nodes, elements=elements, pairs=pairs, lower_nodes=list(lower),
                upper_nodes=list(upper), load_weights=weights, center=center)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gallery", type=type(GALLERY), default=GALLERY_MODERN)
    parser.add_argument("--evidence", type=type(GALLERY), required=True)
    args = parser.parse_args()
    import json
    template = json.loads((GALLERY / "normal_free_dofs/source/ProjectParameters.json").read_text())
    generated = [make(data, template, args.gallery) for data in definitions()]
    json_file(args.evidence / "benchmark_definitions.json", generated)


if __name__ == "__main__":
    main()
