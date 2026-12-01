"""Probe response dispatch flags for the native laws (Task 03b diagnostics)."""
import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL
from tests.common import MaterialPoint


def probe(name, flags):
    p = MaterialPoint(name)
    options = KM.Flags()
    for flag in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN,
                 KM.ConstitutiveLaw.COMPUTE_STRESS,
                 KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR):
        options.Set(flag, flag in flags)
    p.parameters.SetOptions(options)
    try:
        p.evaluate((0.002, 0.0, 0.0))
        return f"OK stress={tuple(round(p.stress[i], 6) for i in range(3))}"
    except Exception as exc:
        return f"RAISED {type(exc).__name__}: {str(exc).splitlines()[0][:120]}"


for name in ("projected", "j2"):
    for label, flags in (
        ("stress-only", {KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_STRESS}),
        ("tensor-only", {KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR}),
        ("both", {KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_STRESS,
                  KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR}),
    ):
        print(f"{name:10s} {label:12s} {probe(name, flags)}")
