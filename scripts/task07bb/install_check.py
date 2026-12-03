"""Verify the pinned installation and the incrementally staged application.

Differs from ``scripts/check_native_install.py`` in one respect only: the staging
application is expected to resolve from ``$TASK07BB_STAGE`` because only that
shared library was rebuilt for Task 07b-B, while every other module and the Core
library must resolve inside the pinned stock prefix.
"""

import hashlib
import importlib
import os
from pathlib import Path
import re
import sys


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


prefix = Path(os.environ["KRATOS_INSTALL"]).resolve()
stage = Path(os.environ["TASK07BB_STAGE"]).resolve()
pin = "96bad120e292818e24589cb5edc5a1237c89c550"
stock_core = "fda39024b9492ced6121ff29d0351f105380c4bb6e184741e700a1b82a2e43f5"

km = importlib.import_module("KratosMultiphysics")
version = km.Kernel.Version()
print(f"Kratos version {version}")
revision = re.search(r"-([0-9a-f]{7,40})-Release(?:-|$)", version)
if not revision or not pin.startswith(revision[1]):
    raise RuntimeError(f"Expected pinned v10.4.3 Release, got {version}")

apps = ("LinearSolversApplication", "StructuralMechanicsApplication", "ConstitutiveLawsApplication",
        "ContactStructuralMechanicsApplication", "ShellConstitutiveLawsApplication",
        "ShellContactApplication")
for name in ["KratosMultiphysics", "Kratos", *(f"KratosMultiphysics.{app}" for app in apps),
             *(f"Kratos{app}" for app in apps)]:
    module = importlib.import_module(name)
    path = Path(module.__file__).resolve()
    staged = name == "KratosShellConstitutiveLawsApplication"
    allowed = stage if staged else prefix
    print(f"{name} {path} sha256={digest(path)}")
    if not path.is_relative_to(allowed):
        raise RuntimeError(f"{name} imported from {path}, expected under {allowed}")

core = prefix / "libs" / "libKratosCore.so"
if digest(core) != stock_core:
    raise RuntimeError(f"Core is not the pinned stock build: {core}")
print(f"libKratosCore.so {core} sha256={stock_core}")

shared = stage / "libKratosShellConstitutiveLawsCore.so"
print(f"staged application library {shared} sha256={digest(shared)}")
for required in ("ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw",
                 "PlaneStressJ2Projected5DLaw", "PlaneStressJ2ProjectedLaw",
                 "PlaneStressJ2ElastoPlasticLaw"):
    present = km.KratosGlobals.HasConstitutiveLaw(required)
    print(f"registered {required}: {present}")
    if not present:
        raise RuntimeError(f"{required} is not registered")
law = km.KratosGlobals.GetConstitutiveLaw("ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw")
print(f"section law info '{law.Info()}' strain size {law.GetStrainSize()} "
      f"working space {law.WorkingSpaceDimension()} stress measure {law.GetStressMeasure()}")
if law.GetStrainSize() != 8 or law.WorkingSpaceDimension() != 3:
    raise RuntimeError("the new section law advertises the wrong dimensions")
if law.Info() != "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw":
    raise RuntimeError(f"unexpected law identity {law.Info()}")
inner = km.KratosGlobals.GetConstitutiveLaw("PlaneStressJ2Projected5DLaw")
print(f"inner law info '{inner.Info()}' strain size {inner.GetStrainSize()}")
if inner.GetStrainSize() != 5:
    raise RuntimeError("the inner law is not five-component")
sys.exit(0)
