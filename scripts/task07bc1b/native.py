"""Use the C1 observer with the experimental MITC4 selected through Properties."""

import numpy as np

from scripts.task07bb import native as N
from scripts.task07bc1.native_element import KM, NativeElement, trace
from scripts.task07bc1b.acceptance import variables


class LocalElement(NativeElement):
    def __init__(self, nodes, stabilization=0.0, legacy=False, initialize=True):
        super().__init__(nodes, stabilization, legacy=legacy, initialize=False)
        if legacy:
            # The container overload returns a copy in the archived Python binding.
            self.props.GetSubProperties(2).SetValue(KM.CONSTITUTIVE_LAW,
                KM.KratosGlobals.GetConstitutiveLaw(N.THREE_COMPONENT_INNER).Clone())
        self.props.SetValue(variables()[0], N.FY*N.THICKNESS)
        if initialize:
            trace.initialize(self.element, self.info)

    def begin(self):
        self.info[KM.STEP] += 1
        super().begin()

    def trial(self):
        return unpack_trial(self.element.CalculateOnIntegrationPoints(variables()[1], self.info))

    def authorize(self):
        return np.asarray(self.element.Calculate(variables()[1], self.info))

    def lhs(self):
        lhs = KM.Matrix()
        self.element.CalculateLeftHandSide(lhs, self.info)
        return np.asarray(lhs)

    def rhs(self):
        rhs = KM.Vector()
        self.element.CalculateRightHandSide(rhs, self.info)
        return np.asarray(rhs)


def unpack_trial(rows):
    if not rows:
        return None
    status = np.asarray(rows[0])
    assert len(status) == 43
    split = 10 + int(status[13])
    return dict(status=status, alpha=np.asarray(rows[1]), strains=np.asarray(rows[2:6]),
                stresses=np.asarray(rows[6:10]), newton=np.asarray(rows[10:split]),
                globalization=np.asarray(rows[split:]))


def record_trial(ev, case, stage, data, **extra):
    status = data["status"]
    ev.add("enhanced_solve_checks", case=case, stage=stage, residual=status[0],
           reference_scale=status[1], tolerance=status[2], rho=status[3], rank=int(status[7]),
           condition=status[8], factored=bool(status[9]), singular_values=status[14:19],
           column_backward_errors=status[19:], **extra)
    for row in data["newton"]:
        ev.add("local_newton_history", case=case, stage=stage, iteration=int(row[0]),
               residual=row[1], condition=row[2], alpha=row[3:8], singular_values=row[8:13],
               correction_backward_error=row[13], step_length=row[14], correction=row[15:20], **extra)
    for row in data["globalization"]:
        ev.add("local_globalization_history", case=case, stage=stage, iteration=int(row[0]),
               step_length=row[1], residual=row[2], accepted=bool(row[3]), condition=row[4], **extra)
