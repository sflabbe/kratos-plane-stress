# 07b-C1.1-C implementation design

The incremental production patch changes only the MITC4 implementation and
header from the archived B patch. The linear element keeps its explicit
`MITC4_EAS_REFERENCE_RESULTANT` activation and requires a finite
`STABILIZATION_FACTOR` in [0, 0.2]. This is the experimental input range.
Mechanical qualification depends on the load, mesh and boundary conditions.

- Append the factor to B's configuration snapshot. Changes to reference
  coordinates, elastic properties, section identity or factor still require a
  fresh element. Retain the existing restart and cloning restrictions.
- Retain the local row already computed by `CalculateBMatrix` at each of the
  four Gauss points. For each node the nonzero entries in local x translation,
  y translation and normal rotation are `[-Ny/2, Nx/2, -N]`.
- Store one fixed coefficient per point. The virgin isotropic section has
  `C00 = C11 = E h / (1 - nu²)`, `C01 = nu C00` and `C22 = G h`.
  Substitution into `0.2 s W (C00 - 2 C01 + C11 + C22)` gives
  `s W G h`. Use the existing reference membrane matrix's entry
  `C22` for the simplified, cancellation-free evaluation. `W` is in mm²,
  `G h` in N/mm, and the coefficient in N·mm. The dimensionless row
  contraction measures spin minus interpolated normal rotation.
- After checking and condensing the physical enhanced equations, add
  `k bᵀ b` to the tangent and subtract `k bᵀ (b u)` from the native RHS.
  Both are derivatives of `0.5 k (b u)²`. Perform assembly in the same fixed
  local frame as the physical terms before transformation to global axes.
  Preserve the stock body load and skip both additions at zero factor.
- Retain the section responses, enhanced equations, checked solve,
  diagnostics and acceptance boundaries in B. The guarded driver's final
  RHS rebuild evaluates the same drilling force used by Newton. The added
  potential is independent of enhancement and committed material history.

Verification pairs fresh zero-factor and positive-factor elements at identical
targets and histories. The independent geometry reconstruction supplies the
expected rows, force, matrix, potential and mode reductions. Native stock
coefficient observations provide a separate virgin check. Compare complete and
normal-rotation-row derivatives in the work-conjugate scaling
`u_scaled = (u, L theta)` with `L = sqrt(area)`. Smooth branch-preserving
relative tolerance is 1e-6.

For structural histories use the accumulated absolute trapezoidal physical
nodal work, with floor `1e-8 E h A` in N·mm per mesh. Screen peak absolute
artificial stored energy and accumulated absolute drilling work against this
physical scale at each accepted step (1%). Screen positively resolved
physical-mode shifts against the corresponding zero-factor directional
stiffness (2%). A near-zero reference below `1e-10` times the restricted
scaled stiffness norm is a mechanism diagnostic. Report the imposed-drilling
historical ratios using their original scales separately. S03 retains the exact
archived zero-drilling input and remains outside the structural envelope.
