# No Tension Shell Patch

**Validation candidate; native execution pending.**

A 10 x 10 mm flat square of thickness 2 mm with two linear thin-shell triangles (legacy element in v10.4.3). Uses `NormalElasticNoTensionPlaneStressLaw` directly in the shell section. All nodal translations and rotations are prescribed through the stock vector assignment process. No custom analysis stage or solver. This is a displacement-driven membrane patch, not a free-DOF structural benchmark. Units: N, mm, MPa.

## Run

```bash
cd source
python MainKratos.py
```

Open `source/vtk_output/` in ParaView for displacement and reaction fields. Sum the X reactions of nodes 2 and 3 or Y reactions of nodes 3 and 4; divide the signed resultant by 20 mm² to recover membrane stress (check reaction sign convention). The analytical targets are:

At t=0.25, strain=-0.00005 and stress=-15 MPa in both directions; at t=1, strain=+0.0004 and stress=0 (slack). Right/top edge reaction magnitude: 300 N at t=0.25, zero at t=1.

These are predicted values, not measured output. No bending, shear, mesh convergence or large-deformation validation is claimed.
