# Normal Full Overlap

Two 10 x 10 mm elastic shell plates, reference overlap 100 mm². Master thickness 2 mm; slave thickness 4 mm. Reference physical gap 0.05 mm. Normals face each other. Units: N, mm, MPa. Normal penalty 2 N/mm³, tangential penalty 1 N/mm³, friction coefficient 0. The geometry and all loading are specified in the canonical input files. Contact pairing is explicit and fixed.

From `source/`, run `python MainKratos.py` after building the optional contact application. VTK contains shell elements and nodal reactions (not coupling geometries).

## Analytical references (not measured native results)

At `t=1`: total normal reaction magnitude **10 N** per plate; tangential reaction zero.

For friction, the magnitude of the eccentric reaction moment about the y-axis equals tangential resultant times half the relevant shell thickness (master: 1 mm, slave: 2 mm). Opening resets the tangential spring reference at each accepted open increment; reclosure with no new tangential movement has zero tangential reaction.

All displacements and rotations are prescribed. This is a reaction/segmentation patch, not a demonstration of global Newton convergence. See the native regression test and contact validation plan.
