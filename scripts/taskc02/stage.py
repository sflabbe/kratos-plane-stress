"""Small read-only observables around the pinned structural solver path."""
from pathlib import Path

import numpy as np

from scripts.taskc02.fail_fast import KM, StructuralMechanicsAnalysis
from scripts.taskc02.native import DOFS, native, rhs, samples
from scripts.taskc02.oracle import Contact


class ObservedStage(StructuralMechanicsAnalysis):
    def __init__(self, path=Path("ProjectParameters.json")):
        project = KM.Parameters(path.read_text(encoding="utf-8"))
        super().__init__(KM.Model(), project)
        solver = self._GetSolver()
        settings = solver.settings
        self.criteria = native.Criteria(settings["residual_relative_tolerance"].GetDouble(),
                                        settings["residual_absolute_tolerance"].GetDouble())
        self.criteria.SetEchoLevel(settings["echo_level"].GetInt())
        self.skyline = native.Skyline()
        solver._CreateConvergenceCriterion = lambda: self.criteria
        solver._CreateLinearSolver = lambda: self.skyline
        self.part = None

    def Initialize(self):
        super().Initialize()
        self.part = self.model["Structure"]
        self.nodes = list(self.part.Nodes)
        self.locations = np.array([[n.X0, n.Y0, n.Z0] for n in self.nodes])
        self.node_ids = {n.Id: i for i, n in enumerate(self.nodes)}

    def state(self):
        return np.array([[n.GetSolutionStepValue(v) for v in DOFS] for n in self.nodes])

    def set_state_temporarily(self, vector):
        for node, vals in zip(self.nodes, vector):
            for var, value in zip(DOFS, vals):
                node.SetSolutionStepValue(var, float(value))

    def reactions(self):
        return np.array([[*n.GetSolutionStepValue(KM.REACTION), *n.GetSolutionStepValue(KM.REACTION_MOMENT)]
                         for n in self.nodes])

    def solve_details(self, status, calls):
        info = self.part.ProcessInfo
        dofs = self._GetSolver()._GetBuilderAndSolver().GetDofSet()
        last = self.criteria.iterations[-1] if self.criteria.iterations else None
        return dict(step=info[KM.STEP], time=info[KM.TIME], actual_solver_status=status,
                    free_dofs=sum(not d.IsFixed() for d in dofs),
                    iterations=info[KM.NL_ITERATION_NUMBER], linear_solves=self.skyline.calls-calls,
                    residual_force_l2_N=last.residual_force if last else None,
                    residual_moment_l2_Nmm=last.residual_moment if last else None)

    def contact_pairs(self, definition):
        for offset, (sid, mid) in enumerate(definition["pairs"], 100):
            c = self.part.GetCondition(offset)
            slave, master = (self.part.GetElement(el) for el in (sid, mid))
            sids = [self.node_ids[n.Id] for n in slave.GetGeometry()]
            mids = [self.node_ids[n.Id] for n in master.GetGeometry()]
            s, m = self.locations[sids], self.locations[mids]
            hs, hm = (e.Properties[KM.THICKNESS] for e in (slave, master))
            ref = Contact(s[:, :2], m[:, :2], (hs, hm), s[0, 2]-m[0, 2], definition["penalty"])
            xyw, _ = samples(s+ref.rs, m+ref.rm, ref.n, np.zeros(3), np.eye(3))
            ref.set_samples(xyw)
            yield c, sids+mids, ref

    def contact_rhs(self, c):
        return rhs(c, self.part.ProcessInfo)
