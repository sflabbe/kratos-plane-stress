# Stock shell contact diagnostics

These eight inputs use the Kratos v10.4.3 `StructuralMechanicsAnalysis`, the static contact solver, and `PenaltyContactProcess`. The MDPA defines oppositely oriented stock surface conditions on the shell nodes. The search creates the paired mortar conditions. All shell translations and rotations are prescribed, so the supports measure reactions under a prescribed rigid plate motion.

Run `python MainKratos.py` from the chosen case's `source` directory with the pinned stock environment active. From the repository root, `python -m unittest tests.test_stock_shell_contact -v` checks the eight decks through the stock analysis lifecycle and tests the segmentation utility independently.

- [A · Physical gap](a_physical_gap/README.md)
- [B · Physical friction](b_physical_friction/README.md) and [midsurface control](b_midsurface_control/README.md)
- [C · 100%](c_overlap_100/README.md), [75%](c_overlap_075/README.md), [50%](c_overlap_050/README.md), [25%](c_overlap_025/README.md), and [0%](c_overlap_000/README.md) initial overlap

The unit system is N, mm, and MPa. The shells have thicknesses of 2 and 4 mm, Young's modulus of 210,000 MPa, Poisson's ratio of 0.3, and zero density. The QUAD4 decks use MITC4 with a thickness-integrated plane-stress law. The TRI3 decks use `ShellThinElement3D3N` with the stock linear-elastic plane-stress law. The contact process sets a constant stock nodal penalty of 2, disables penalty adaptation, and uses order-two integration with default segmentation.

The measured results and source references are in the [findings](../../../../docs/stock_shell_contact_findings.md).
