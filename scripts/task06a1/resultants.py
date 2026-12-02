"""Re-evaluate fresh 06a plastic section rows with dimensional tolerances."""
import csv
import sys
from pathlib import Path

import numpy as np

from kratos_section import FY, RefSection
from section import H, write_rows


def compare(out):
    tolerances = {"P": 1e-4, "C": .005}
    components = ["Nxx", "Nyy", "Nxy", "Mxx", "Myy", "Mxy", "Vyz", "Vxz"]
    rows, histories = [], {}
    with (out / "regression/section_plastic_comparison.csv").open(newline="", encoding="utf-8") as file:
        for row in csv.DictReader(file):
            config = row["config"]
            if config not in tolerances:
                continue
            key = (config, row["history"])
            if key not in histories:
                histories[key] = RefSection("modal")
            ref = histories[key]
            q = [float(row[f"g{i}"]) for i in range(8)]
            expected, layer_rows = ref.trial(q)
            actual = [float(row[k]) for k in components]
            abs_err = np.abs(np.subtract(actual, expected))
            tolerance = tolerances[config]
            bending_weight = sum(w*abs(z) for w,z in zip(ref.weights, ref.coords))
            bounds = tolerance * np.array([H]*3 + [bending_weight]*3 + [H]*2)
            scales = bounds * (FY / tolerance)
            sig = np.asarray([s for _,s in layer_rows])[[0, -1]]
            vm = np.sqrt(sig[:, 0]**2 - sig[:, 0]*sig[:, 1] + sig[:, 1]**2 + 3*sig[:, 2]**2)
            vm_error = max(np.abs(vm - [float(row["vm_top_surface"]), float(row["vm_bottom_surface"])]))
            assert max(abs_err / bounds) <= 1 and vm_error <= tolerance
            rows.append(dict(law=row["inner_law"], history=row["history"], step=row["step"],
                             N_error_N_per_mm=max(abs_err[:3]), M_error_N_mm_per_mm=max(abs_err[3:6]),
                             V_error_N_per_mm=max(abs_err[6:]), peak_error_over_yield_scale=max(abs_err/scales),
                             N_tolerance_N_per_mm=bounds[0], M_tolerance_N_mm_per_mm=bounds[3],
                             V_tolerance_N_per_mm=bounds[6],
                             surface_mises_error_MPa=vm_error, surface_mises_tolerance_MPa=tolerance,
                             max_error_over_tolerance=max(max(abs_err/bounds), vm_error/tolerance),
                             status="PASS"))
            ref.commit(q)
    assert len(rows) == 72
    write_rows(out, "section_resultant_acceptance.csv", rows)
    print("verified 72 projected/constrained section rows using dimensioned tolerances")


if __name__ == "__main__":
    compare(Path(sys.argv[1]))
