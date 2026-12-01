"""Verify the revision and import locations of a Task 03a installation."""
import importlib
from pathlib import Path
import re
import sys


prefix = Path(sys.argv[1]).resolve()
apps = (
    "LinearSolversApplication", "StructuralMechanicsApplication", "ConstitutiveLawsApplication",
    "ContactStructuralMechanicsApplication", "ShellConstitutiveLawsApplication", "ShellContactApplication",
)
km = importlib.import_module("KratosMultiphysics")
version = km.Kernel.Version()
print(f"Kratos version {version}")
pin = "96bad120e292818e24589cb5edc5a1237c89c550"
revision = re.search(r"-([0-9a-f]{7,40})-Release(?:-|$)", version)
if not revision or not pin.startswith(revision[1]):
    raise RuntimeError(f"Expected pinned v10.4.3 Release, got {version}")

modules = ["KratosMultiphysics", "Kratos", *(f"KratosMultiphysics.{app}" for app in apps),
           *(f"Kratos{app}" for app in apps)]
for name in modules:
    module = importlib.import_module(name)
    path = Path(module.__file__).resolve()
    print(f"{name} {path}")
    if not path.is_relative_to(prefix):
        raise RuntimeError(f"{name} imported from outside {prefix}")
