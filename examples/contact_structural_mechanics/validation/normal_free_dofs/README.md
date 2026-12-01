# Normal contact with free shell DOFs

Two coincident 10 x 10 mm MITC4 plates, master thickness 2 mm, slave thickness 4 mm. The reference midsurface separation is 2.95 mm, so the physical gap is -0.05 mm. All rotations and in-plane displacements are fixed. The master is fixed; the four slave z translations are free. Four stock `PointLoadCondition3D1N` conditions apply a total compressive force of 20*t N. Normal penalty 2 N/mm³; friction zero. The initial interference makes the normal contact stiffness active at the first Newton iteration.

## Independent analytical reference

For the uniform translation mode, the shell strains vanish. The overlap area A=100 mm² and normal penalty k=2 N/mm³ give total normal stiffness 200 N/mm. Equilibrium requires `g=-20*t/200=-0.1*t mm`, hence `u_z=0.05-0.1*t mm`. At t=1 all four free slave z translations must equal -0.05 mm. The master supports 20 N; the slave has no prescribed z reaction. The native regression checks the entire time history, not just the end point.

Run `python MainKratos.py` from `source/` after building the optional contact application. This is a minimal active-contact equilibrium test, not a demonstration of general shell contact stability or contact search. Native execution is pending.
