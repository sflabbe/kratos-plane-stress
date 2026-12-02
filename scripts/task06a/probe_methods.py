import KratosMultiphysics as KM
strat = KM.ResidualBasedNewtonRaphsonStrategy
ms = [m for m in dir(strat) if not m.startswith("_")]
with open("/mnt/c/Users/sflab/.vibe-scratch/strat_methods.txt", "w") as f:
    f.write("\n".join(ms))
me = [m for m in dir(KM.Element) if not m.startswith("_")]
with open("/mnt/c/Users/sflab/.vibe-scratch/elem_methods.txt", "w") as f:
    f.write("\n".join(me))
print("ok")
