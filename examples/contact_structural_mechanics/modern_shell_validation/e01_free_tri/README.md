# C01b-E01 e01_free_tri

CSDSG3ThickShellLinearElement3D3N below CSDSG3ThickShellLinearElement3D3N in N-mm units. The reference midsurfaces are separated by 2.95 mm and parent thicknesses are 2 and 4 mm. The reference contact normal is +z. Normal and tangential penalties are 2 and 0 N/mm³ with friction coefficient 0. The upper shell uses LinearElasticPlaneStress2DLaw with five through-thickness points.

Four free slave vertical translations. The uniform solution is w = 0.05 − F/200 mm. The final support reaction is 20 N.

Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. The four input files are self-contained within that environment.
