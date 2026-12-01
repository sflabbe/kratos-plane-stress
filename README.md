# Shell constitutive laws for Kratos Multiphysics

A small, additive C++ application implementing three isotropic, small-strain plane-stress laws. It does not contain custom shell elements, commercial geometry, external meshing or UI dependencies. An optional, independent [shell face contact staging application](applications/ShellContactApplication/README.md) is available for evaluation. Material parameters are supplied through Kratos `Properties`. The implementation is intended for review and eventual integration into Kratos, not as a new solver.

| Registered law | Formulation | Parameters |
|---|---|---|
| `PlaneStressJ2ElastoPlasticLaw` | 3D backward-Euler radial return with local sigma_zz=0 constraint; safeguarded root solve, adaptive substepping | E, nu, yield stress, optional linear isotropic hardening H >= 0 |
| `PlaneStressJ2ProjectedLaw` | Direct associated J2 projected return, one monotonic scalar consistency equation and analytic tangent | E, nu, yield stress; perfect plasticity only |
| `NormalElasticNoTensionPlaneStressLaw` | Ideal normal-elastic no-tension (NENT), spectral compression/open/slack branches and branch tangent | E, nu |

Both J2 laws use engineering shear strain and commit state only on finalization. NENT is reversible, with exactly zero tensile stiffness in its slack branch; a global load-controlled solve may be singular. None of the laws is a finite-strain model, fracture criterion or general anisotropic shell law. See [formulations](docs/formulations.md) and [upstream review plan](docs/upstream.md).

## Build (Linux, source checkout)

Baseline: Kratos v10.4.3, commit `96bad120e292818e24589cb5edc5a1237c89c550`. Python, NumPy, CMake, compatible C++ compiler, Boost and other standard Kratos source-build prerequisites are needed. Use the same interpreter for compilation and execution (the source project used Python 3.13).

```bash
git clone --branch v10.4.3 --depth 1 https://github.com/KratosMultiphysics/Kratos.git ../Kratos
python3 -m venv .venv
source .venv/bin/activate
pip install numpy
scripts/build.sh ../Kratos
source scripts/env.sh
```

This configures the official source tree with the external application appended to `KRATOS_APPLICATIONS` and installs locally under `.build/install`. No changes are made to upstream sources. A full Kratos build is required; a pip-only install is not sufficient for this C++ extension. Other tags, platforms and compiler combinations are unverified.

## Canonical Kratos examples

Four independent validation cases under `examples/structural_mechanics/validation/`, each with `README.md` and a `source/` directory containing `MainKratos.py`, `ProjectParameters.json`, `StructuralMaterials.json`, and `Mesh.mdpa`. The standard `StructuralMechanicsAnalysis` owns the entire lifecycle. The only extra imports register the constitutive laws.

```bash
# From the repository root, after sourcing scripts/env.sh:
cd examples/structural_mechanics/validation/j2_projected_shell_patch/source
python MainKratos.py
```

| Case | Mesh | Response |
|---|---|---|
| `j2_hardening_shell_patch` | 2 TRI3 | J2 with isotropic hardening |
| `j2_projected_shell_patch` | 2 TRI3 | Perfect-plastic projected J2 |
| `no_tension_shell_patch` | 2 TRI3 | Compression to slack |
| `j2_projected_mitc4_patch` | 1 MITC4 | Stock thickness-integrated projected J2 |

All are four-node affine membrane patches with all kinematics prescribed by stock processes. They produce VTK displacements and reactions. See [example notes](examples/README.md) for limitations, especially legacy TRI3 and MITC4 EAS incompatibility risk with ideal NENT. The native run has not been performed here.

Material-point and direct local assembly helpers now live exclusively in `tests/`. They are not required by the examples.

## Verification

```bash
# Static input checks and independent closed-form smoke tests (no Kratos required)
python -m unittest tests.test_reference tests.test_canonical_inputs -v
# Native C++ material and shell tests: no silent skipping of missing runtime
python -m unittest tests.test_native tests.test_canonical_native -v
```

The native suite includes elasticity, biaxial yield, hardening, pure shear, unloading, trial-state idempotence, nonproportional cross-variant comparison, finite-difference tangents, no-tension branches and membrane integration. Native execution is mandatory before claiming validation of this extraction. See [validation status](docs/validation.md).

## Optional shell face contact

See [ShellContactApplication](applications/ShellContactApplication/README.md) and its [verification plan](docs/shell_contact_verification.md). Five canonical contact cases are kept under `examples/contact_structural_mechanics/validation/`, separate from the existing four constitutive examples. The portable contact kernel and input checks pass; the native contact build and stock comparison are pending.

## License / provenance

MIT
