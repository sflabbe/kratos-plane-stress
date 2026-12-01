# J2 Projected Mitc4 Patch

**Validation candidate; native execution pending.**

A 10 x 10 mm flat square of thickness 2 mm with one MITC4 element. Uses `PlaneStressJ2ProjectedLaw` through the stock thickness-integrated shell law. All nodal translations and rotations are prescribed through the stock vector assignment process. No custom analysis stage or solver. This is a displacement-driven membrane patch, not a free-DOF structural benchmark. Units: N, mm, MPa.

## Run

```bash
cd source
python MainKratos.py
```

Open `source/vtk_output/` in ParaView for displacement and reaction fields. Sum the X reactions of nodes 2 and 3 or Y reactions of nodes 3 and 4; divide the signed resultant by 20 mm² to recover membrane stress (check reaction sign convention). The analytical targets are:

At t=1, stress = 235 MPa for perfect plasticity; right/top edge resultant magnitude = 4700 N.

These are predicted values, not measured output. No bending, shear, mesh convergence or large-deformation validation is claimed.
