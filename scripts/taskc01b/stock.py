"""Observe the existing C01a stock MITC4 decks in the staged working directory."""
import json
from pathlib import Path
import runpy
import sys

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics.StructuralMechanicsApplication import structural_mechanics_analysis

from scripts.taskc01b.campaign import json_file


def main(output):
    rows = []

    class StockObservation(structural_mechanics_analysis.StructuralMechanicsAnalysis):
        def FinalizeSolutionStep(self):
            super().FinalizeSolutionStep()
            part = self.model["Structure"]
            pairs = part.GetSubModelPart("ComputingContact").Conditions
            slave = list(part.GetSubModelPart("Slave").Nodes)
            master = list(part.GetSubModelPart("Master").Nodes)

            def average(nodes, field):
                return float(np.mean([n.GetSolutionStepValue(field) for n in nodes]))

            def reaction(nodes):
                return np.sum([[*n.GetSolutionStepValue(KM.REACTION),
                                *n.GetSolutionStepValue(KM.REACTION_MOMENT)] for n in nodes], axis=0).tolist()

            z = float(np.mean([n.Z for n in slave])-np.mean([n.Z for n in master]))
            hs = part.GetProperties()[2][KM.THICKNESS]
            hm = part.GetProperties()[1][KM.THICKNESS]
            rows.append(dict(time=part.ProcessInfo[KM.TIME], actual_stock_midplane_gap_mm=z,
                face_gap_target_mm=z-(hs+hm)/2, ux_mm=average(slave, KM.DISPLACEMENT_X),
                uz_mm=average(slave, KM.DISPLACEMENT_Z), thickness_mm=[hm, hs], candidate_force_target_N=
                200*max(0., (hs+hm)/2-z), master_reaction=reaction(master), slave_reaction=reaction(slave),
                pairs=len(pairs), active_slave_nodes=sum(n.Is(KM.ACTIVE) for n in slave),
                stock_pair_sizes=[len(c.EquationIdVector(part.ProcessInfo)) for c in pairs],
                average_stock_weighted_gap=float(np.mean([n.GetSolutionStepValue(CSMA.WEIGHTED_GAP)
                                                         for n in slave])),
                stock_rotational_dofs_in_pair=any(d.GetVariable().Name().startswith("ROTATION")
                    for c in pairs for d in c.GetDofList(part.ProcessInfo))))

    structural_mechanics_analysis.StructuralMechanicsAnalysis = StockObservation
    try:
        runpy.run_path("MainKratos.py", run_name="__main__")
    finally:
        json_file(Path(output), rows)


if __name__ == "__main__":
    main(sys.argv[1])
