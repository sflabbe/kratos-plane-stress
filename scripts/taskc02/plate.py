"""Observe equilibrium and fixed-field quadrature for the two plate meshes."""
import json
from pathlib import Path
import sys

import numpy as np

from scripts.taskc01b.campaign import json_file
from scripts.taskc02.gate_b import quadrature
from scripts.taskc02.oracle import Contact, maxabs
from scripts.taskc02.native import DOFS, wrench
from scripts.taskc02.stage import ObservedStage


class Plate(ObservedStage):
    def __init__(self):
        super().__init__()
        self.case = json.loads(Path("Case.json").read_text())
        self.rows = []
        self.pressure = []

    def Initialize(self):
        super().Initialize()
        self.pairs = list(self.contact_pairs(self.case))
        self.dense = [Contact(ref.slave, ref.master, ref.h, ref.g0+sum(ref.h)/2,
                              ref.penalties, quadrature(ref.polygon, 48)) for _, _, ref in self.pairs]
        self.area = sum(c.ReferenceOverlapArea() for c, _, _ in self.pairs)
        assert abs(self.area-400.) <= 1e-8
        self.upper = [self.node_ids[i] for i in self.case["upper_nodes"]]
        self.lower = [self.node_ids[i] for i in self.case["lower_nodes"]]
        self.center = self.node_ids[self.case["center"]]

    def SolveSolutionStep(self):
        calls = self.skyline.calls
        ok = super().SolveSolutionStep()
        state = self.state()
        details = self.solve_details(ok, calls)
        active = 0
        contact = np.zeros_like(state)
        numerical_dense = 0.
        discrete_max_error = 0.
        pressures = []
        integration_count = 0
        for (c, ids, ref), fine in zip(self.pairs, self.dense):
            r = self.contact_rhs(c)
            contact[ids] += r.reshape(-1, 6)
            d = ref.evaluate(state[ids], tangent=False)
            r_fine = fine.evaluate(state[ids], tangent=False)
            numerical_dense += r_fine["rhs"].reshape(-1, 6)[:len(ref.slave), 2].sum()
            active += np.count_nonzero(d["branch"])
            pressures.extend(d["pressure"])
            self.pressure.extend(dict(step=details["step"], condition_id=c.Id, x_mm=x, y_mm=y,
                raw_weight_mm2=w, gap_mm=g, pressure_MPa=p, active=bool(g < 0))
                for (x, y), w, g, p in zip(ref.xy, ref.w, d["gap"], d["pressure"]))
            integration_count += len(ref.w)
            discrete_max_error = max(discrete_max_error, maxabs(r-d["rhs"]))
        reactions = self.reactions()
        reactions[[[not node.IsFixed(v) for v in DOFS] for node in self.nodes]] = 0.
        external = reactions.copy()
        load = self.case["steps"][details["step"]-1]["load"]
        external[self.center, 2] -= load
        global_wrench = wrench(self.locations, external)
        self.rows.append(dict(**details, accepted=ok is True, applied_downward_N=load,
            upper_reaction_N=reactions[self.upper, 2].sum(), lower_reaction_N=reactions[self.lower, 2].sum(),
            native_contact_N=contact[self.upper, 2].sum(), center_w_mm=state[self.center, 2],
            fixed_configuration_dense_contact_N=numerical_dense, discrete_max_local_error=discrete_max_error,
            contact_conditions=len(self.pairs), overlap_area_mm2=self.area,
            total_points=integration_count, active_points=int(active), pressure_range_MPa=[min(pressures), max(pressures)],
            reference_equilibrium_wrench=global_wrench.tolist(),
            equilibrium_max_abs=maxabs(global_wrench)))
        if ok is not True:
            raise RuntimeError(f"Plate step {details['step']} failed")
        return ok


if __name__ == "__main__":
    stage = Plate()
    try:
        stage.Run()
    finally:
        json_file(Path(sys.argv[1]), dict(rows=stage.rows, pressure=stage.pressure))
    if any(max(r["discrete_max_local_error"], r["equilibrium_max_abs"]) > 1e-5 for r in stage.rows):
        raise SystemExit(1)
