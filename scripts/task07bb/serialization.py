"""Native section serializer round trip and restored continuation.

The section law is attached to one ModelPart property set, a non-trivial mixed
elastoplastic history is committed through the public constitutive-law interface,
the whole ModelPart is serialized with the native Kratos serializer and loaded
into a fresh ModelPart. The restored section is then compared with the original
committed diagnostics and driven further against an uninterrupted control.

The scope is section serialization only. Complete element EAS history,
corotational state, contact state and transactional solver rollback are outside
this document.
"""

import argparse
import csv
import json
import os
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL  # noqa: F401

from scripts.task07a.package import json_file
from scripts.task07bb import native as N
from scripts.task07bb.report import Evidence

# A mixed path that reaches partial through-thickness plasticity, unloading and
# a non-proportional reload, so the restored layer histories are non-trivial.
PATH = (
    np.array([1.2e-3, -0.4e-3, 0.5e-3, 1.4e-3, -0.3e-3, 0.6e-3, 1.1e-3, -0.8e-3]),
    np.array([2.4e-3, 0.2e-3, -0.7e-3, 3.0e-3, 0.5e-3, -1.1e-3, 2.1e-3, 1.4e-3]),
    np.array([1.7e-3, 0.6e-3, 0.2e-3, 2.1e-3, -0.4e-3, 0.7e-3, 1.3e-3, -0.5e-3]),
)
CONTINUATION = (
    np.array([2.9e-3, -0.8e-3, 1.0e-3, 3.6e-3, 0.7e-3, -0.5e-3, 2.8e-3, 0.4e-3]),
    np.array([1.1e-3, 0.3e-3, -0.4e-3, 1.6e-3, 0.2e-3, -0.3e-3, 0.9e-3, 0.6e-3]),
)


def serialize(model_part, path):
    KM.Serializer(str(path)).Save("ModelPart", model_part)


def deserialize(path):
    model = KM.Model()
    model_part = model.CreateModelPart("Section")
    KM.Serializer(str(path)).Load("ModelPart", model_part)
    return model_part


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out
    limits = json.loads((out / "acceptance_metrics.json").read_text(encoding="utf-8"))
    tolerance = limits["clone_continuation_absolute"]

    section = N.NativeSection()
    for target in PATH:
        section.commit(target)
    committed = section.committed()

    # Attach the driven law to the property set so the native serializer sees it.
    section.props.SetValue(KM.CONSTITUTIVE_LAW, section.law)
    archive = out / "logs" / "section_serializer_round_trip.bin"
    candidates = (archive, archive.with_name(archive.name + ".rest"))
    for path in candidates:
        path.unlink(missing_ok=True)
    serialize(section.mp, archive)
    restored_part = deserialize(archive)
    restored_law = restored_part.GetProperties()[1].GetValue(KM.CONSTITUTIVE_LAW)
    restored = N.NativeSection._from_law(restored_law, section.geometry, section.props,
                                         section.mp.ProcessInfo)

    configuration = restored.configuration()
    original = section.configuration()
    rows = []

    def record(name, value, reference, tolerance_value, note):
        rows.append(dict(check=name, restored=value, reference=reference,
                         difference=abs(value - reference), tolerance=tolerance_value,
                         status="PASS" if abs(value - reference) <= tolerance_value else "FAIL",
                         note=note))

    record("thickness", configuration["thickness"], original["thickness"], 0.0,
           "reference thickness restored exactly")
    record("thickness_points", float(configuration["points"]), float(original["points"]), 0.0,
           "composite Simpson count restored exactly")
    record("layer_coordinates", N.absmax(configuration["coordinates"] -
                                         original["coordinates"]), 0.0, 0.0,
           "fixed thickness coordinates restored exactly")
    record("layer_weights", N.absmax(configuration["weights"] - original["weights"]), 0.0, 0.0,
           "physical quadrature weights restored exactly")
    record("layer_profile", N.absmax(configuration["profile"] - original["profile"]), 0.0, 0.0,
           "fixed parabolic profile restored exactly")
    record("material_parameters",
           max(abs(configuration.get("young_modulus", N.E) - N.E),
               abs(configuration.get("poisson_ratio", N.NU) - N.NU),
               abs(configuration.get("yield_stress", N.FY) - N.FY)), 0.0, 0.0,
           "homogeneous material parameters restored through the layer prototype")

    restored_committed = restored.committed()
    record("committed_strain", N.absmax(np.array(restored_committed["strain"]) -
                                        np.array(committed["strain"])), 0.0, 0.0,
           "accepted generalized strain restored")
    record("committed_resultant", N.absmax(np.array(restored_committed["resultant"]) -
                                           np.array(committed["resultant"])), 0.0, 0.0,
           "generalized resultants restored")
    record("committed_layer_stress",
           N.absmax(np.array(restored_committed["layer_stress"]) -
                    np.array(committed["layer_stress"])), 0.0, 0.0,
           "committed five-component layer stresses restored")
    record("committed_layer_plastic",
           N.absmax(np.array(restored_committed["layer_plastic"]) -
                    np.array(committed["layer_plastic"])), 0.0, 0.0,
           "complete committed plastic strain tensors restored")
    record("committed_alpha", N.absmax(np.array(restored_committed["alpha"]) -
                                       np.array(committed["alpha"])), 0.0, 0.0,
           "equivalent plastic strain per layer restored")
    record("committed_dissipation", abs(restored_committed["plastic_dissipation"] -
                                        committed["plastic_dissipation"]), 0.0, 0.0,
           "integrated plastic dissipation restored")

    control = N.NativeSection()
    for target in PATH:
        control.commit(target)
    source_error = N.absmax(np.array(control.committed()["layer_stress"]) -
                            np.array(committed["layer_stress"]))
    record("control_replay", source_error, 0.0, tolerance,
           "an independent control section reproduces the archived history")

    errors = []
    for target in CONTINUATION:
        control.commit(target)
        restored.commit(target)
        errors.append(max(N.absmax(np.array(control.committed()["layer_stress"]) -
                                   np.array(restored.committed()["layer_stress"])),
                          N.absmax(np.array(control.committed()["resultant"]) -
                                   np.array(restored.committed()["resultant"]))))
    record("restored_continuation", max(errors), 0.0, tolerance,
           "restored section follows the uninterrupted control after a divergent reload")

    with (out / "serialization_checks.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    # The pinned Python serializer writes the binary payload next to the requested
    # name, so every produced file is recorded instead of assuming one name.
    present = [path for path in candidates if path.exists()]
    if not present:
        raise RuntimeError("the native serializer produced no archive")
    status = "PASS" if all(row["status"] == "PASS" for row in rows) else "FAIL"
    json_file(out / "serialization_summary.json", dict(
        status=status,
        archives=[str(path.relative_to(out)) for path in present],
        archive_bytes=sum(path.stat().st_size for path in present),
        checks=len(rows), tolerance_absolute=tolerance,
        scope="one section instance; no element EAS, corotational, contact or solver rollback state",
        path=[list(map(float, target)) for target in PATH],
        continuation=[list(map(float, target)) for target in CONTINUATION]))
    print(status)
    if status != "PASS":
        for row in rows:
            if row["status"] != "PASS":
                print(row)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
