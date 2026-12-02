# C01b-N02 n02_quad_slave_swapped

MITCThickShellElement3D4N below CSDSG3ThickShellLinearElement3D3N in N-mm units. The reference midsurfaces are separated by 3.05 mm and parent thicknesses are 2 and 4 mm. The reference contact normal is −z. Normal and tangential penalties are 2 and 0 N/mm³ with friction coefficient 0. The upper shell uses LinearElasticPlaneStress2DLaw with five through-thickness points.

Same two physical bodies and loading as the TRI3-slave case, with master and slave exchanged. The normal is −z and the area is 50 mm².

Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. The four input files are self-contained within that environment.
