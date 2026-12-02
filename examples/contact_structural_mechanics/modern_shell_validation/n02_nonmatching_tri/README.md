# C01b-N02 n02_nonmatching_tri

CSDSG3ThickShellLinearElement3D3N below CSDSG3ThickShellLinearElement3D3N in N-mm units. The reference midsurfaces are separated by 3.05 mm and parent thicknesses are 2 and 4 mm. The reference contact normal is +z. Normal and tangential penalties are 2 and 0 N/mm³ with friction coefficient 0. The upper shell uses LinearElasticPlaneStress2DLaw with five through-thickness points.

The rectangle intersection is 50 mm². The final force is 5 N at pressure 0.1 MPa. Pair overlap and nodal forces are integrated independently.

Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. The four input files are self-contained within that environment.
