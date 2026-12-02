# C01b-C02-C c_combined_constrained

MITCThickShellElement3D4N below MITCThickShellElement3D4N in N-mm units. The reference midsurfaces are separated by 0.653 mm and parent thicknesses are 0.8 and 0.5 mm. The reference contact normal is +z. Normal and tangential penalties are 200 and 30 N/mm³ with friction coefficient 0.3. The upper shell uses PlaneStressJ2ElastoPlasticLaw with five through-thickness points.

Use the C02-C observer to apply the iteration cap at the specified attempt. The standard MainKratos.py launcher solves the uninterrupted loading path.

Run `python3 MainKratos.py` from this directory in the selected G01d Release environment. The four input files are self-contained within that environment.
