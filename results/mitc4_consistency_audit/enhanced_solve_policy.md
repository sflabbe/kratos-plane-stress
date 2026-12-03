# Enhanced block numerical policy

For positive surface measures and symmetric PSD section tangents,

```text
H = Σ Wj Gjᵀ Cj Gj
vᵀ H v = Σ Wj ||Cj^(1/2) Gj v||²
ker(H) = ∩ ker(Cj^(1/2) Gj).
```

The sum of nonnegative terms can vanish only if every term vanishes. The section tangent is itself a positively weighted sum of layer virtual-work maps in the supported formulation, so the argument extends to all layers whose tangents satisfy the PSD assumption. It does not extend to arbitrary softening or nonsymmetric tangents or follow from the solvability of pointwise thickness condensation.

The archived square singular fixture has `ex=.003` and `ey=(.5−ν)fy/(E√.75)`. The null vector is the first membrane enhancement, producing alternating pure `εxx` at the surface points and the same direction in every layer. The active stress has `σyy=σxx/2` and zero shear. For associated J2 with plane stress this makes the retained plastic-flow direction pure x. The assembled quadratic form is within about `1.7×10⁻¹³` of zero and the square-root sum clipped only at negative roundoff is below `10⁻²⁹`. Independent constrained-3D integration gives the same null and numerical rank. Its layer tangents directly confirm the alignment. [Null and range diagnostics](enhanced_range_space_checks.csv) · [Layer leakage](enhanced_null_layer_checks.csv)

Let `D=diag(H_elastic)^−½` from the fixed reference elastic block. Validate finite positive scales, finite inputs and finite outputs. Solve using `Hs=D H D` and `bs=D b`. Scale nodal translation and rotation coupling columns consistently using the characteristic length. Use pivoted solves against the residual and individual coupling columns. Check the factorization status and independently estimate singular values on this small system. Count singular values above `10⁻¹⁰ σ_max`. Require rank five and `5 ε κ₂(Hs) ≤ 10⁻⁷`, which reserves one tenth of the allowed smooth tangent error for a first-order roundoff budget. It is an engineering screen for correctly scaled inputs and does not bound errors in the assembled physical tangent. Verify every RHS normwise backward error `||Hs x − bs||₂/(||Hs||₂||x||₂+||bs||₂) ≤ 10⁻¹²`, with an exact-zero RHS/solution treated explicitly, and also the reassembled enhanced residual at the actual trial target. Store condition, scaled singular values, solve status and actual residual. Never form an explicit inverse for production condensation. A rank-revealing solve or inertial diagnostic should report unsupported sign changes separately if broader sections are contemplated.

| Calibration | Scaled condition | Decision under proposed screen |
|---|---:|---|
| Elastic square | 1 | Eligible |
| Square, distorted and slender smooth plastic controls | about 1.59–2.19 | Eligible |
| Offsets 10⁻⁴, 10⁻⁵ and 10⁻⁶ | about 8.41×10², 8.24×10⁴ and 8.24×10⁶ | Eligible subject to per-RHS and residual checks |
| Offset 10⁻⁸ and limit | about 8.24×10¹⁰ and 1.11×10¹⁶ | Reject |

At offset 10⁻⁸ the smallest singular value is nonzero and the native inverse defect is about `8.92×10⁻⁶`. The exact-limit block has a roundoff-scale singular value and native inverse defect `0.4358448031`. The latter even changes the native scaled Schur norm materially relative to its immediate neighbor. Small backward error in a compatible RHS is insufficient by itself. A future solve audit should also measure change in the Schur products under controlled perturbations to calibrate the forward budget. [Conditioning controls](enhanced_rank_diagnostics.csv) · [Native comparison](baseline_reproduction.csv)

For symmetric singular H and a null basis Z, compatibility requires `Zᵀ rα=0` and `Zᵀ Kαu=0`. Then the affine solution family is nonunique in alpha. The nodal condensed force and tangent are independent of representative if `Kuα Z=0`. The archived fixture satisfies these relations to roundoff at its evaluated state. The independent small controls separately inject residual or coupling leakage. The compatible control has identical projected nodal force for two representatives. The incompatible coupling control changes that force. Range-space compatibility at one point cannot guarantee branch stability, uniqueness of accepted layer strains or validity away from that point. A generalized Schur complement is a future research option. Initial support explicitly rejects both compatible and incompatible deficient states before accepted finalization.
