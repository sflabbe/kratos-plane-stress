# Drilling residual and its derivative

The installed linear `MITCThickShellElement3D4N` uses the pinned implementation in `applications/StructuralMechanicsApplication/custom_elements/shell_elements/mitc_thick_shell_element_3D4N.cpp`. Lines 866–878 define the row `b_j`, with entries `[-N_y/2, N_x/2, -N]` for local `ux, uy, rz` at each node. The fixed-frame rotation maps this row to global DOFs. The scalar strain is `q_j = b_j u`.

In `CalculateAll` at lines 1025–1052 the code multiplies the section tangent by surface weight `W_j` and then calls `CalculateEquivalentShearModulus` (1146–1153). The stabilized coefficient for each point is

```text
k_j = 0.2 * factor * W_j * (C00 - 2 C01 + C11 + C22)
factor = Properties[STABILIZATION_FACTOR] when specified, 0.1 by default
```

The default constant is in the declaration at line 88. This is a linear combination of membrane tangent entries, evaluated again at each point during assembly. There is no maximum, absolute value or selected station. The function can change with enhanced strain, layer history and active material branches. `D06` therefore brackets a change of constitutive branch and marks the coefficient-selection-index experiment inapplicable. On each side the physical section response has its own tangent. No classical derivative is assigned at the switch.

The stabilization appears in the positive internal force as `r_d = sum_j b_j^T k_j q_j`. The native RHS carries its negative. The LHS contribution is `sum_j b_j^T k_j b_j`, which is the fixed-coefficient derivative. At fixed alpha the differentiable recomputed response has the extra term `sum_j b_j^T q_j (partial k_j/partial u)`. On the enhanced-equilibrium branch use `D k_j = partial_u k_j - partial_alpha k_j solve(H,K_au)` in that term. Drilling contributes no enhanced equation in the pinned implementation.

The coefficient derivatives were estimated by central finite differences of the four reconstructed coefficients separately. The independent residual uses the recalculated coefficients. A paired native run forms differences between fresh default-drilling and zero-drilling elements with identical loading prefixes. The two routes agree on the derivative and reproduce the omitted term. Varying normal rotations independently keeps the physical generalized strains unchanged in this planar kinematics. A pure normal–normal rotation block retains its frozen derivative because the section tangent is independent of those rotations. The large omissions in the normal-rotation rows occur in their coupling to strain-producing DOFs.

With constant `k_j`, the quadratic energy `sum_j k_j q_j²/2` has the observed force. If `k_j` is recomputed from strain, differentiating that expression also gives a force term `sum_j (q_j²/2) D k_j`, absent from the observed force. At mixed plastic states the measured Jacobian is nonsymmetric even though the native LHS is symmetric. A scalar potential with a smooth symmetric Hessian cannot generate the measured local force map on those branches. A different energy-based stabilization would require its own force and derivative.
