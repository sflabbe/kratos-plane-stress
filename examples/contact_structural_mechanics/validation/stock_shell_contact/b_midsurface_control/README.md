# B · Midsurface positive control

The otherwise identical QUAD4 setup starts with a 0.01 mm nodal-surface gap. A 0.11 mm closure gives a 0.10 mm midsurface penetration by time 1. The prescribed +X motion then reaches 0.20 mm at time 2. Compare the direct contact DOF list and contact residual to the measured nodal force and rotational reactions. This deck deliberately interpenetrates the physical shell thicknesses to activate the stock midsurface formulation. Run `python MainKratos.py` from `source`.
