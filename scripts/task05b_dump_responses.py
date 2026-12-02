#!/usr/bin/env python3
"""Task 05b — deterministic response dump for bitwise baseline-vs-optimized
comparison of the native laws over the Task 05 workloads.

For each law (default: projected; j2 as control) and each workload CSV:
preload (committed), then for every trial input dump the combined
stress + full 3x3 tangent + committed observables (plastic strain vector,
equivalent plastic strain, dissipation) after the trial; for workload H also
walk the accepted history with evaluate+finalize per step.

Output rows are printed with repr-level precision so two runs can be diffed
bitwise. Run inside Debian WSL2 with the respective install on PYTHONPATH:
  python3 scripts/task05b_dump_responses.py --laws projected --out dump.csv
"""
import argparse
import csv
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

from tests.common import MaterialPoint

ROOT = Path(__file__).resolve().parents[1]
WL = ROOT / "results" / "constitutive_performance" / "workloads"


def fmt(x):
    return repr(float(x))


def dump_point(point, law_name, wl, kind, idx, strain, stress, tangent, commit):
    law = point.law
    ep = law.GetValue(SCL.SHELL_CL_PLASTIC_STRAIN_VECTOR)
    eq = law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
    diss = law.GetValue(SCL.SHELL_CL_PLASTIC_DISSIPATION)
    vmm = law.GetValue(SMA.VON_MISES_STRESS)
    row = [law_name, wl, kind, str(idx),
           fmt(strain[0]), fmt(strain[1]), fmt(strain[2]),
           fmt(stress[0]), fmt(stress[1]), fmt(stress[2]),
           fmt(vmm)]
    for i in range(3):
        for j in range(3):
            row.append(fmt(tangent[i][j]))
    row += [fmt(ep[0]), fmt(ep[1]), fmt(ep[2]), fmt(eq), fmt(diss), str(int(commit))]
    return ",".join(row)


def response(point, strain):
    options = KM.Flags()
    options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, True)
    options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
    options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, True)
    point.parameters.SetOptions(options)
    for i, v in enumerate(strain):
        point.strain[i] = v
    point.law.CalculateMaterialResponsePK2(point.parameters)
    stress = tuple(point.stress[i] for i in range(3))
    tangent = tuple(tuple(point.tangent[i, j] for j in range(3)) for i in range(3))
    return stress, tangent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--laws", default="projected")
    ap.add_argument("--out", default="-")
    args = ap.parse_args()
    out = open(args.out, "w") if args.out != "-" else None
    import sys
    sink = out if out else sys.stdout
    sink.write("law,workload,kind,index,exx,eyy,gamma,sx,sy,txy,vmm,"
               "c00,c01,c02,c10,c11,c12,c20,c21,c22,psx,psy,pgamma,eqps,diss,commit\n")
    for law_name in args.laws.split(","):
        for path in sorted(WL.glob("*.csv")):
            wl = path.stem
            preload, trials, history = [], [], []
            with path.open() as f:
                for line in f:
                    if not line.strip() or line.startswith("#"):
                        continue
                    p = line.strip().split(",")
                    if p[0] == "P":
                        preload.append(tuple(float(x) for x in p[1:4]))
                    elif p[0] == "T":
                        trials.append(tuple(float(x) for x in p[1:4]))
                    elif p[0] == "S":
                        history.append(tuple(float(x) for x in p[1:4]))
            point = MaterialPoint(law_name)
            for s in preload:
                stress, tangent = response(point, s)
                point.law.FinalizeMaterialResponsePK2(point.parameters)
            for idx, s in enumerate(trials):
                stress, tangent = response(point, s)
                sink.write(dump_point(point, law_name, wl, "trial", idx, s, stress, tangent, False) + "\n")
            for idx, s in enumerate(history):
                stress, tangent = response(point, s)
                point.law.FinalizeMaterialResponsePK2(point.parameters)
                sink.write(dump_point(point, law_name, wl, "history", idx, s, stress, tangent, True) + "\n")
    if out:
        out.close()


if __name__ == "__main__":
    main()
