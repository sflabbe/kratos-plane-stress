# C01b-F01 f01_cycle_tri

CSDSG3ThickShellLinearElement3D3N below CSDSG3ThickShellLinearElement3D3N in N-mm units. The reference midsurfaces are separated by 3.05 mm and parent thicknesses are 2 and 4 mm. The reference contact normal is +z. Normal and tangential penalties are 2 and 1 N/mm³ with friction coefficient 0.3. The upper shell uses LinearElasticPlaneStress2DLaw with five through-thickness points.

20 N at full compression, 1 N in first stick and 6 N at the first slip cap. The signed force at each face acts at offsets 1 and 2 mm.

Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. The four input files are self-contained within that environment.
