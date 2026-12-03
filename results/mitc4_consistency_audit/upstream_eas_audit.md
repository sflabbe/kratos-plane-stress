# Kratos modern MITC4 enhanced state

The [source inventory](kratos_revision_inventory.json) records v10.4.3, the latest published release v10.4.4, and public master at retrieval. All retain the modern linear and corotational registrations and use the same path for the class template. The names also coexist with other thick-shell registrations. Match the exact modern name when reproducing.

| Mechanism | v10.4.3 | v10.4.4 | Master |
|---|---|---|---|
| Enhanced modes | Five reference-geometry membrane modes | Same | Same |
| Surface residual and blocks | `GaussPointComputation_Step2` accumulates `res = -rα`, `L = Kαu`, `H = Kαα` at actual trial `(u, α)` | Same | Same |
| Assembly base | `CalculateAll` computes local nodal vector from step-0 values. This vector is transient | Same | Same |
| Storage base | `InitializeSolutionStep` copies accepted vector and alpha. `FinalizeNonLinearIteration` subtracts stored vector and then stores latest callback vector | Same | Same |
| Update | `α ← α + H⁻¹(res − L Δu)` with callback-to-callback or accepted-to-first-callback increment | Same | Same |
| Prescribed changes before first assembly | Already enter B times current displacement. Also enter callback increment if absent from stored vector | Same mechanism | Same mechanism |
| RHS-only and repeat assembly | Base RHS calls `CalculateAll` with both stiffness and residual requested. Repeated assembly overwrites blocks using current alpha and leaves the stored callback vector intact | Same | Same |
| Global acceptance | Newton updates nodes, calls the scheme's iteration finalization and can rebuild RHS before nodal post-criteria. No independent enhanced criterion | Same | Same ordering. Saved DOF vector resize flag differs |
| Accepted section strain | Element finalization forms `B u + G α` and finalizes each section from this strain before committing enhanced storage | Same | Same |

`G_j=(det J_0/det J_j) F_0^{-1} E(ξ,η)`, with first row `[ξ,0,0,0,ξη]`, second `[0,η,0,0,−ξη]`, third `[0,0,ξ,η,ξ²−η²]` and five zero rows. The geometry-specific `F_0` is reconstructed in C1. The source uses `Lᵀ` for the nodal coupling, valid for the symmetric tested section. The 2×2 quadrature includes surface Jacobians. Displacement and residual scales do not make callback-to-callback and assembly-to-update increments interchangeable.

The standard static scheme updates free DOFs through its updater and delegates iteration callbacks. The builder assembles residuals and applies the fixed-DOF treatment. Consequently a prescribed offset can be in the first assembly without being part of the free Newton vector. The stock residual criterion only sees active global DOFs. `AnalysisStage.RunSolutionLoop` calls finalization after its solve call, while the established C02-C stage checks the result first. Master adds output overloads for shell force, moment, shear, surface stress and local axes. The legacy wrapper's matrix-valued output path changes accordingly. These paths are separate from EAS assembly and finalization. [Pinned C1 audit](../five_component_element_qualification/eas_source_audit.md) · [Source hashes and URLs](kratos_source_comparison.csv)

**Classification.** The S01 source mechanism persists on both newer snapshots. A1 executes v10.4.3. The later snapshots were inspected only. A narrow upstream change should own the enhanced trial state at the actual evaluation target and expose a noncommitting acceptance result.
