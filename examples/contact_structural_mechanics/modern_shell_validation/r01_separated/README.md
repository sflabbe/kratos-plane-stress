# C01b-R01 r01_separated

MITCThickShellElement3D4N below MITCThickShellElement3D4N in N-mm units. The reference midsurfaces are separated by 3.03 mm and parent thicknesses are 2 and 4 mm. The reference contact normal is +z. Normal and tangential penalties are 2 and 1 N/mm³ with friction coefficient 0.4. The upper shell uses LinearElasticPlaneStress2DLaw with five through-thickness points.

A common infinitesimal motion gives zero relative face motion on coincident reference faces. At nonzero separation the relative term is omega × (gap n). Rotation about n contributes zero to theta × r.

Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. The four input files are self-contained within that environment.
