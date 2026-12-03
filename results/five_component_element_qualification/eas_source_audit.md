# Pinned linear MITC4 enhanced assumed strain

The audited source is `applications/StructuralMechanicsApplication/custom_elements/shell_elements/mitc_thick_shell_element_3D4N.cpp` at revision `96bad120e292818e24589cb5edc5a1237c89c550`. Its implementation and declaration match the pinned Git blobs by raw SHA-256. The file paths and digests are in [upstream_source_verification.json](upstream_source_verification.json).

## Geometry and integration

| Source lines | Observed operation |
|---|---|
| 26–86 | `MITC4Params` constructs four tying rows from oriented reference edges. It builds a shear transformation from the two reference-axis angles. |
| 204–252 | `EASOperator` computes the center Jacobian, its determinant, and a geometry-dependent 3×3 discrete transformation. It starts a fresh accumulation of the enhanced residual and blocks. |
| 259–285 | `GaussPointComputation_Step1` adds five enhanced modes to the three membrane entries. |
| 817–920 | `CalculateBMatrix` builds the physical membrane and bending rows, the scalar drilling row and the distortion-dependent MITC shear rows. The last two rows are stored in YZ, XZ order. |
| 926–1082 | `CalculateAll` computes the reference frame and physical surface measure, evaluates the Cauchy response, integrates all blocks, condenses, transforms to global coordinates and adds body loads. |
| 418–444 | `CalculateMaterialResponse` passes the eight-component `B u + G alpha` with `USE_ELEMENT_PROVIDED_STRAIN` to the actual section instance. |

Let `J = d(X,Y)/d(xi,eta)` have the natural derivative directions along its rows. Let `a,b,c,d` be the entries of `J` at the center in row-major order. The exact transformation and interpolation used in the code are

```text
F0 = [[a*a, b*c, 2*a*b], [b*c, d*d, 2*c*d], [a*c, b*d, a*d+b*c]]
E  = [[xi, 0, 0, 0, xi*eta], [0, eta, 0, 0, -xi*eta],
      [0, 0, xi, eta, xi*xi-eta*eta]]
G  = (det(J0)/det(J)) solve(F0, E)
W  = ip.Weight()*det(J)
```

In the element, `InvertMatrix3` forms the inverse of `F0`. The reference uses a linear solve and reproduces the pinned entries, including the `b*c` term in both off-diagonal positions shown above. The linear element projects displacements and rotations into a fixed frame. For these planar fixtures, the first axis follows edge 1–2 and the normal follows the cross product of the two diagonals. The MITC construction interpolates opposite tying-edge components and multiplies them by geometry-dependent vector lengths divided by `8 det(J)` before the shear transformation and row assignment. All geometry calculations use the quadrilateral's coordinates. The reconstruction was checked against the native reference frame, all four surface weights and all 24 fixed-alpha basis strains on every geometry. The serialized blocks and committed strain also check the effect of the enhanced operator.

## Block assembly and signs

`GaussPointComputation_Step2`, lines 292–312, assembles `H = K_aa`, `L = K_au` and `res = -r_a`. The couplings in `L` include membrane–bending and membrane–shear entries. The quadrature weight is already in the section resultant and tangent passed to this function. `CalculateAll` assembles `-r_u` on the RHS and `K_uu` on the LHS with the respective drilling contributions. In `ComputeModfiedTangentAndResidual`, lines 319–336, uBLAS `lu_factorize` factors a 5×5 copy with a permutation matrix. A substitution against the identity stores the inverse in `Hinv`. The code does not test the factorization return value here. It adds `L^T H^-1 r_a` to the RHS and subtracts `L^T H^-1 L` from the LHS. The symmetry of the section tangent justifies the use of `L^T` for the other coupling block in the tested scope. The reference assembles both blocks and uses solves throughout.

At enhanced equilibrium, the implicit derivative is `d alpha/du = -solve(H,K_au)`. With drilling disabled, the derivative of `r_u(u,alpha*(u))` is `K_uu - K_ua solve(H,K_au)`. At arbitrary state the Schur elimination of the *increment equations* uses the same block formula and the signed condensed RHS `-r_u + K_ua solve(H,r_a)`. For the positive condensed force expression `r_u - A r_a` with `A = K_ua H^-1`, its fixed-alpha derivative is `K_uu - A K_au - (D_u A) r_a`. The last term vanishes at enhanced equilibrium. At an arbitrary state it can be significant. The `P03` and distorted `P05` fixed-alpha diagnostics reproduce this term with independent finite differences and a separate native residual evaluation.

## State and actual nonlinear callbacks

| Source | What it does |
|---|---|
| Element lines 101–149 | Initializes five trial and five committed enhanced variables. At step entry storage copies the accepted displacement and accepted enhanced variables into trial storage. |
| Element lines 156–170, 502–514 | At iteration finalization the callback obtains the updated local nodal state. It uses `du = u_updated - u_stored` and applies `alpha ← alpha + Hinv (res - L du)` using the previous accumulation. It stores `u_updated`. |
| Element lines 172–200, 1239–1255 | The serializer stores trial `A0`, accepted `A1`, the trial and accepted nodal vectors, the negative enhanced residual, the inverse block and the coupling block. |
| Element lines 521–618 | The begin-step callback initializes material response where required. It restores accepted enhanced storage at the end of the element callback. |
| Element lines 624–727, 448–474 | The end-step callback recomputes the generalized strain at the current nodal state with the current enhanced variables. The four material instances finalize from these strains, then enhanced storage commits its trial values. There is no local re-equilibration before acceptance. |
| `base_shell_element.cpp`, 341–351 | The public RHS-only entry point also computes the tangent while assembling the RHS. |
| `kratos/solving_strategies/strategies/residualbased_newton_raphson_strategy.h`, 942–986 and 996–1064 | The strategy assembles and solves, updates the nodal solution, calls `FinalizeNonLinIteration`, rebuilds the RHS when requested, and evaluates the global convergence criterion. |

The element uses the increment relative to its stored displacement. When the prescribed DOFs have already changed before first assembly, this difference contains that prescribed change as well as the current Newton correction. The first `S01` assembly used the target prescribed translations and rotations while the stored displacement was still zero. Its after-callback enhanced residual was 27.2226 N/mm. The free transverse equilibrium converged in one iteration, so a synchronizing iteration did not occur. A rebuilt RHS can expose the residual to global nodal convergence evaluation, which does not independently monitor the enhanced residual. The native accepted layers matched the actual unsynchronized generalized strains. The maximum difference from the equilibrated accepted strain was `7.12e-5`.

The two observations use separate methods. A verification-only loop at prescribed `u` calls the installed element's update and assembles again to synchronize its state. The independent Newton solve integrates its own sections and measures the residual directly. Real solver experiments read the EAS state through Kratos' serializer before and after the normal callbacks. The observation scheme delegates each production operation once, and the same `S01` discrepancy appears with the standard scheme. Uncondensed `K_uu` and `r_u` are recovered algebraically from the native Schur arrays, while `L`, `Hinv`, `res` and both copies of the enhanced state are observed in the serializer. The read-only snapshot does not recover section trial tangents or manufacture a full block assembly inside the element. The reference supplies those quantities independently.
