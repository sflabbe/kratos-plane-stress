import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

names = [c for c in dir(CLA) if "Law" in c]
print("CLA Law classes:")
for n in names:
    print("  ", n)
