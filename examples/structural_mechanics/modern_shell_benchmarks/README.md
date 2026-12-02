# Modern shell structural benchmarks

These are standalone Kratos v10.4.3 static examples in N, mm and MPa. Each uses
the upstream thickness-integrated isotropic law with five Simpson points and
either the CSDSG3 or MITC4 family. The examples share E = 210000 MPa,
Poisson ratio 0.3 and yield stress 235 MPa where applicable.

| Case | Loading and equilibrium unknowns |
|---|---|
| M01F | Right-edge tensile force, elastic material, free axial and transverse translations away from the support |
| M01 | Right-edge imposed extension, perfect plasticity, free transverse contraction, unloading to zero force and reloading |
| B01 | Cylindrical bending with a linearly clamped root and imposed tip rotation. The strip solves its axial and transverse translations and interior rotations. |
| B02 | Cylindrical bending with independent tip traction and rotation histories. Axial extension and interior displacements and rotations follow from equilibrium. |
| P01 | Simply supported square with sinusoidal pressure. Interior transverse displacements and compatible plate rotations follow from equilibrium. |

With the previously qualified Release installation, run from the repository root in Debian WSL.

```bash
bash scripts/task06b/run_example.sh examples/structural_mechanics/modern_shell_benchmarks/b01_mitc4
```

For a standalone run, set `PYTHONPATH` and `LD_LIBRARY_PATH` to the Kratos installation,
enter a case directory and run `OMP_NUM_THREADS=1 python3 -u MainKratos.py`.
`BenchmarkSetup.py` applies constraints and nodal resultants at each fixed increment.
The inherited analysis lifecycle uses the standard static solver.

The numerical comparison, independent references and load subdivisions are
reproducible from the archived evidence. [Findings](../../../docs/structural_benchmark_findings.md)
[Reproduction commands](../../../results/structural_benchmarks/REPRODUCE.md)
