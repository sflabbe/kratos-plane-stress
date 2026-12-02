# C01b-E03 e03_constrained

MITCThickShellElement3D4N below MITCThickShellElement3D4N in N-mm units. The reference midsurfaces are separated by 0.653 mm and parent thicknesses are 0.8 and 0.5 mm. The reference contact normal is +z. Normal and tangential penalties are 200 and 30 N/mm³ with friction coefficient 0.3. The upper shell uses PlaneStressJ2ElastoPlasticLaw with five through-thickness points.

The transverse load acts on a free center with a prescribed affine axial extension. Expect simultaneous contact, friction and yielding.

Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. The four input files are self-contained within that environment.
