# C01b-E02 b_plate_4x4

MITCThickShellElement3D4N below MITCThickShellElement3D4N in N-mm units. The reference midsurfaces are separated by 0.653 mm and parent thicknesses are 0.8 and 0.5 mm. The reference contact normal is +z. Normal and tangential penalties are 200 and 0 N/mm³ with friction coefficient 0. The upper shell uses LinearElasticPlaneStress2DLaw with five through-thickness points.

Clamped plate with a center point load. The lower plate is fully supported.

Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. The four input files are self-contained within that environment.
