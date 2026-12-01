#!/usr/bin/env python3
"""Task 05 — API-level (Python-interface) constitutive benchmark (Sec 6.2).

Times the SAME deterministic workloads through the Python bindings:
the stock law via the registered name + ReadMaterialsUtility (pattern of
tests/test_upstream_s235.py), the two custom laws via tests.common.MaterialPoint.
These are API-level measurements: they include Python interpreter and pybind11
call overhead and are reported separately from the native kernel timings.

Writes results/constitutive_performance/python_interface_timing.csv.
Run in the pinned WSL2 environment:
  wsl bash -c 'cd <repo> && source scripts/wsl_env.sh && taskset -c 6 python3 scripts/run_python_interface_benchmark.py'
"""
import csv
import json
import tempfile
import time
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication  # noqa: F401  registers the stock law
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL  # noqa: F401
from tests.common import MaterialPoint, E, NU, FY

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "constitutive_performance"
WL = RES / "workloads"
LAW = "SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises"
REPS, BATCHES = 5, 12


def load_workload(name):
    preload, trials, history = [], [], []
    with (WL / f"{name}.csv").open(encoding="utf-8") as f:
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
    return preload, trials, history


class StockPoint:
    """Stock-law material point through the Python interface (registered name)."""

    def __init__(self):
        self.model = KM.Model()
        mp = self.model.CreateModelPart("Point")
        info = mp.ProcessInfo
        info.SetValue(KM.DOMAIN_SIZE, 2)
        info.SetValue(KM.NL_ITERATION_NUMBER, 1)
        info.SetValue(KM.STEP, 2)  # avoid the stock STEP==1 elastic-only branch
        nodes = [mp.CreateNewNode(i, *xyz) for i, xyz in enumerate(
            [(0., 0., 0.), (1., 0., 0.), (0., 1., 0.)], 1)]
        self.geo = KM.Triangle2D3(*nodes)
        materials = {"properties": [{"model_part_name": "Point", "properties_id": 1,
                                      "Material": {"constitutive_law": {"name": LAW},
                                                   "Variables": {"YOUNG_MODULUS": E, "POISSON_RATIO": NU,
                                                                 "YIELD_STRESS": FY, "HARDENING_CURVE": 3,
                                                                 "FRACTURE_ENERGY": 1000.0, "DENSITY": 0.0,
                                                                 "THICKNESS": 1.0},
                                                   "Tables": {}}}]}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "Materials.json"
            path.write_text(json.dumps(materials), encoding="utf-8")
            settings = KM.Parameters(json.dumps({"Parameters": {"materials_filename": str(path)}}))
            KM.ReadMaterialsUtility(settings, self.model)
        self.props = mp.GetProperties()[1]
        self.law = self.props.GetValue(KM.CONSTITUTIVE_LAW).Clone()
        self.shape = KM.Vector(3)
        for i in range(3):
            self.shape[i] = 1.0 / 3.0
        self.law.InitializeMaterial(self.props, self.geo, self.shape)
        if self.law.Check(self.props, self.geo, info) != 0:
            raise RuntimeError("stock Check failed")
        self.params = KM.ConstitutiveLawParameters(self.geo, self.props, info)
        self.strain, self.stress, self.tangent = KM.Vector(3), KM.Vector(3), KM.Matrix(3, 3)
        self.params.SetStrainVector(self.strain)
        self.params.SetStressVector(self.stress)
        self.params.SetConstitutiveMatrix(self.tangent)
        self.params.SetShapeFunctionsValues(self.shape)
        self.params.SetOptions(self._options(True, True))
        self.mp, self.info = mp, info

    @staticmethod
    def _options(stress, tangent):
        opts = KM.Flags()
        opts.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, True)
        opts.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, stress)
        opts.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, tangent)
        return opts

    def evaluate(self, strain, commit=False, tangent=False):
        for i, v in enumerate(strain):
            self.strain[i] = float(v)
        self.params.SetOptions(self._options(True, tangent))
        self.law.CalculateMaterialResponsePK2(self.params)
        out = tuple(float(self.stress[i]) for i in range(3))
        tt = tuple(tuple(float(self.tangent[i, j]) for j in range(3)) for i in range(3))
        if commit:
            self.law.FinalizeMaterialResponsePK2(self.params)
        return out, tt


def main():
    rows = []
    workloads = sorted(p.stem for p in WL.glob("*.csv"))
    for wname in workloads:
        preload, trials, history = load_workload(wname)
        pool = trials if trials else history
        for law_name in ("stock", "j2", "projected"):
            for rep in range(REPS):
                if law_name == "stock":
                    point = StockPoint()
                else:
                    point = MaterialPoint(law_name, 0.0)
                for s in preload:
                    point.evaluate(s, commit=True)
                checksum = 0.0
                for s in pool[:32]:  # warm-up, untimed
                    point.evaluate(s, commit=False)
                for op in ("stress", "tangent", "combined", "increment"):
                    if op == "increment" and not history:
                        continue
                    if law_name != "stock":
                        # MaterialPoint always requests stress+tangent; narrow the
                        # options per op to keep the API-level comparison op-separated.
                        opts = KM.Flags()
                        opts.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, True)
                        opts.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, op in ("stress", "combined", "increment"))
                        opts.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, op in ("tangent", "combined", "increment"))
                        point.parameters.SetOptions(opts)
                    t0 = time.perf_counter()
                    if op == "increment":
                        for s in history:
                            st, _ = point.evaluate(s, commit=True)
                            checksum += sum(st)
                        calls = len(history)
                    else:
                        for _ in range(BATCHES):
                            for s in pool:
                                if law_name == "stock":
                                    st, tt = point.evaluate(s, tangent=(op != "stress"))
                                else:
                                    st, tt = point.evaluate(s)  # options narrowed above
                                checksum += sum(st) + (tt[0][0] if op != "stress" else 0.0)
                        calls = BATCHES * len(pool)
                    t1 = time.perf_counter()
                    rows.append({"law": law_name, "workload": wname, "op": op, "rep": rep,
                                 "calls": calls, "seconds": t1 - t0,
                                 "ns_per_call": (t1 - t0) * 1e9 / calls, "checksum": checksum})
    out = RES / "python_interface_timing.csv"
    with out.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["law", "workload", "op", "rep", "calls", "seconds",
                                          "ns_per_call", "checksum"], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
