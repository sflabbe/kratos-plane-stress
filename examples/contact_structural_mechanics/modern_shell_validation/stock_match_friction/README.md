# C01b-STOCK stock_match_friction

MITCThickShellElement3D4N below MITCThickShellElement3D4N in N-mm units. The reference midsurfaces are separated by 3 mm and parent thicknesses are 2 and 4 mm. The reference contact normal is +z. Normal and tangential penalties are 2 and 1 N/mm³ with friction coefficient 0.3. The upper shell uses LinearElasticPlaneStress2DLaw with five through-thickness points.

Use the original stock B physical geometry and displacement commands. Final normal and tangential force magnitudes are 20 N and 6 N.

Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. The four input files are self-contained within that environment.
