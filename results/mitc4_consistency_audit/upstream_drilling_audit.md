# Kratos drilling across revisions

All three revisions implement the same linear drilling row. For each node the local entries for `ux, uy, rz` are `[−Ny/2, Nx/2, −N]`. Reference geometry supplies derivatives, shape functions and positive surface weights. `CalculateBMatrix` builds the row and `CalculateAll` evaluates the local scalar `q=b u`. The latter computes the weighted coefficient from the **trial** section tangent on every assembly, including calls through the RHS-only entry point.

| Item | v10.4.3 | v10.4.4 | Master |
|---|---|---|---|
| Coefficient | `k_j = 0.2 f W_j (C00 − 2 C01 + C11 + C22)` | Identical | Identical |
| Override | `STABILIZATION_FACTOR` property, default `0.1`, zero removes the term | Identical | Identical |
| Residual and returned tangent | Positive internal `Σ bᵀkq`, assembled with opposite RHS sign. LHS `Σ bᵀkb` | Identical | Identical |
| State derivative | Absent | Absent | Absent |
| Neighboring shear change | uBLAS row projection | Optional Eigen branch writes rows 7 then 6 explicitly | Same branch |

The measured D04 error should persist at source level. On a smooth enhanced equilibrium branch the additional derivative is `Σ bᵀ q Dk` with `Dk = k,u − k,α solve(H,Kαu)` in the fixed frame. It can couple the normal-rotation rows to in-plane strain-producing columns and make the complete derivative nonsymmetric. No classical derivative is assigned at a branch switch. [C1 derivation](../five_component_element_qualification/drilling_source_audit.md) · [Revision inventory](kratos_revision_inventory.json)
