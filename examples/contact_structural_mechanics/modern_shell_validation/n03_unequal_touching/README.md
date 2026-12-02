# C01b-N03 n03_unequal_touching

MITCThickShellElement3D4N below MITCThickShellElement3D4N in N-mm units. The reference midsurfaces are separated by 3.05 mm and parent thicknesses are 2.1 and 4 mm. The reference contact normal is +z. Normal and tangential penalties are 2 and 0 N/mm³ with friction coefficient 0. The upper shell uses LinearElasticPlaneStress2DLaw with five through-thickness points.

Both reference midsurfaces remain 3.05 mm apart. Changing parent thickness moves the initial face gap from 0.05 mm to zero.

Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. The four input files are self-contained within that environment.
