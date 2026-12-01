# Fixed-pair shell face contact — staging application

This optional application adds a small-displacement, fixed-reference-overlap penalty interface between the physical faces of two shell elements. It is independent of the plane-stress constitutive laws. It uses Kratos `PairedCondition`, `ExactMortarIntegrationUtility`, the existing shell DOFs and the standard `StructuralMechanicsAnalysis` lifecycle. It is not a new shell element or a new contact search implementation. The long-term destination, if stock comparison justifies the extension, is `ContactStructuralMechanicsApplication`.

## Build and run

Pinned upstream: Kratos v10.4.3, `96bad120e292818e24589cb5edc5a1237c89c550`. On Linux/WSL, from repository root:

```bash
BUILD_SHELL_CONTACT=1 scripts/build.sh ../Kratos
source scripts/env.sh
python -m unittest tests.test_contact_canonical_native -v
cd examples/contact_structural_mechanics/validation/friction_cycle/source
python MainKratos.py
```

The build adds the stock ContactStructuralMechanicsApplication and this staging application. The original constitutive build is unchanged unless the opt-in environment variable is set. Stock wheels alone cannot load the custom native condition.

Portable C++ regression (Linux or Windows with CMake and a C++17 compiler):

```text
cmake -S applications/ShellContactApplication/tests -B .build/contact-tests
cmake --build .build/contact-tests --config Release
ctest --test-dir .build/contact-tests -C Release --output-on-failure
python -m unittest tests.test_contact_canonical_inputs -v
```

## Input contract

The `.mdpa` contains the real shell elements and nodes; no auxiliary contact nodes are added to the model. The first face of each pair is the slave, the second is the master. Reference normals must face each other, and the master normal must point towards the slave midsurface. Half of each element's `THICKNESS` defines the physical face offset. This explicitly assumes midsurface reference geometry, not an already offset shell reference plane.

The ordinary material reader assigns shell materials and separate contact `Properties`. `INITIAL_PENALTY` (normal pressure per length) and `FRICTION_COEFFICIENT` are stock variables. `SHELL_CONTACT_TANGENTIAL_PENALTY` is the only new variable; it must be positive for frictional contact. It can be omitted for frictionless contact. No hidden stiffness scaling or overlap correction is applied.

The JSON-defined `assign_fixed_shell_contact_pairs_process` creates paired conditions in `ExecuteInitialize`, after materials and DOFs are prepared and before the structural solver is initialized. `pairs` contains `[slave_element_id, master_element_id]`. Condition IDs must be unused. The `model_part_name` must be the structural computing model part; all examples use the main model part. Each pair has distinct physical nodes. `MainKratos.py` contains only imports and the stock analysis-stage invocation. VTK output is restricted to the shell-element submodelpart because the paired geometry is not a visualization element.

Candidate registered conditions:

- `FixedPairShellContactCondition3D3N`
- `FixedPairShellContactCondition3D4N`
- `FixedPairShellContactCondition3D3N4N`
- `FixedPairShellContactCondition3D4N3N`

The same templated implementation covers all four. The canonical gallery currently exercises 3/3 and 4/4; mixed pairs are not natively qualified.

## Scope and limitations

Planar TRI3 and affine (parallelogram) QUAD4 geometries, fixed parallel reference faces, small translations/rotations and fixed contact pairing/segmentation. Opposite face orientations are mandatory. No shell-face/edge search, dynamic overlap or normal updates, finite sliding, corotational rotation updates, restart, MPI, self-contact, or ALM/dual mortar discretization. The contact law is evaluated pointwise on mortar segmentation cells. With spatially varying active sets, fixed quadrature is only an approximation to the contact integral. A separated load-controlled mechanism can be singular. Open accepted steps reset tangential history; opening during a trial evaluation does not commit it. The analytical tangent is nonsymmetric in slip, so use an appropriate nonsymmetric linear solver. The conditions reject single-geometry `Create`, clone and restart rather than silently discarding the pair or history.

Native compile/run is pending. See the [contact verification plan](../../docs/shell_contact_verification.md) for precise status. This is a private review candidate, not a released feature. Licensing and provenance must be resolved separately before publication; no license change is made by this patch.
