# Work-conjugate five-to-eight mapping

Use the canonical section vector `e = [exx, eyy, gxy, kxx, kyy, kxy, gyz, gxz]` and material order `[exx, eyy, gxy, gyz, gxz]`. With `z>0` toward the local top face and a right-handed local frame, `u_x(z)=u_x(0)+z θ_y` and `u_y(z)=u_y(0)−z θ_x` to first order. The curvatures are `θ_y,x`, `−θ_x,y`, `θ_y,y−θ_x,x`. The latter is the engineering twisting curvature. The rotations enter the underlying shear kinematics as `g_yz=w,y−θ_x`, `g_xz=w,x+θ_y` before the element interpolation. With engineering shears the work product uses one copy of each shear stress times the corresponding engineering strain or curvature.

Let `P_el` map the element's generalized vector to the canonical order. It is the identity for MITC4 and swaps final slots 6 and 7 for CSDSG3 (zero-based). Define

```text
e5(z) = B(z) e
B(z)  = [ I3   z I3    0  ]
        [ 0     0    f I2 ]

δW = ∫ σ5 · B δe dz = s8 · δe
s8 = ∫ Bᵀ σ5 dz = [∫σ_m, ∫z σ_m, ∫f τ]ᵀ
C8 = ∫ Bᵀ C5 B dz
s_element = P_elᵀ s8
C_element = P_elᵀ C8 P_el
```

Coordinates, weights and `f` are fixed in the material derivative. For a general map `ε=Φ(e)`, use `J=∂Φ/∂e` with `s=∫Jᵀσ` and `C=∫(Jᵀ C5 J+Σσ_k Hessian(Φ_k))`. In particular a strain-dependent `B(e)` contributes `∂B/∂e · e` to `J`. If an internal state enters the map, the physical/state update must be linearized as a coupled problem, including the derivatives of the state residual and its elimination. Strain-dependent thickness or reference measure would also contribute derivatives of the weights and coordinates. This gate keeps all of these fixed.

If `x=T e` with `T=diag(1,1,1,h,h,h,1,1)`, then `s_x=T⁻ᵀs_e` and `C_x=T⁻ᵀC_e T⁻¹`. Every component of `x` is dimensionless and `s_x,C_x` are in N/mm. The unscaled bending components are moments per width in N·mm/mm. Physical thickness weights sum to `h`.

## Physical correction and pure shear

In the classical elastic energy control, the parabolic stress associated with direct force per width `Q` is `τ=(3Q/2h)(1−ξ²)`, with `ξ=2z/h`. It integrates to `Q`. The energy `∫τ²/(2G) dz = 3Q²/(5Gh)` matches `Q²/(2kGh)` at `k=5/6`. For the strain map the target is `⟨f²⟩=5/6`, where brackets denote the thickness average. Since `⟨(1−ξ²)²⟩=8/15`, the positive parabolic coefficient is `5/4`. Its mean is also `5/6`, so its elastic stress is exactly the classical parabola for the computed force. C achieves the same energy via a constant amplitude `√(5/6)`. U uses amplitude one.

Let `F_n=∫ f^n dz`, `τ_y=f_y/√3`, and `g=|γ|`. For P above first yield the plastic interior extends to `|ξ|<a = √(1−τ_y/(G g f_max))`. Set `a=0` below yield. The zeroth, first and second moments of the profile in the plastic region are

```text
P0 = h a
P1 = h c (a − a³/3)
P2 = h c²(a − 2a³/3 + a⁵/5)
```

For U and C, the plastic region changes from empty to full and then `P0=h, P1=F1, P2=F2`. For positive strain on the virgin proportional branch,

```text
γ_y      = τ_y /(G f_max)
Q_g      = G g (F2 − P2) + τ_y P1
Q_direct = G g (F1 − P1) + τ_y P0
dQ_g/dγ  = G (F2 − P2)
Ψ_e      = [G g²(F2 − P2) + τ_y² P0/G]/2
D_p      = τ_y [g P1 − τ_y P0/G]
```

Force changes sign with the strain direction. The same scalar solution multiplies a fixed unit vector in the two shear components because their material shear modulus and yield weights agree. The moving-front terms in the tangent cancel because the two stress branches agree at the front. The continuous positive limits are `τ_y F1` for `Q_g` and `τ_y h` for `Q_direct`. P approaches these limits asymptotically. The Simpson version saturates at a finite strain once all nonzero-`f` points yield, with an unweighted limit of `τ_y` times the sum of the interior weights. The outer weights still contribute to membrane and bending.

The model's nodal equilibrium uses the generalized force `Q_g`. The stress integral `Q_direct` is a diagnostic of the assumed material field. U gives equality. C gives `Q_g = √(5/6) Q_direct` at every history and leaves nonzero surface traction under shear. P gives equality in continuous virgin elasticity and generally differs after plasticity. Zero surface values of `f` and initially zero surface shear history keep the P surfaces shear-free for this isotropic law. Nothing in the fixed map enforces the full local 3D stress-divergence equilibrium.

For elastic proportional unloading from `γ_p>0`, `τ(z)=τ_p(z)+G f(z)(γ−γ_p)` and the generalized slope is `K=G F2`. The first zero-generalized-force strain is `γ_r=γ_p−Q_g(γ_p)/K`, with recoverable energy `Ψ_e(γ_r)=Ψ_e(γ_p)−Q_g(γ_p)²/(2K)`. The unload to this point causes no reverse yield for U, C or P. P can retain self-equilibrated weighted layer residuals and nonzero direct force there. Reversal uses the committed `γ_p,local` at each layer and clips `G(fγ−γ_p,local)` to `[−τ_y,τ_y]` on a proportional path. `D_p=τ_y Σ|Δγ_p,local|` at material level with subsequent thickness integration.

## Numerical size treatment

- S1 replaces `f` with `√η f`, where `η=1/[1+0.1(L/h)²]`. Thus `K` scales with `η`, `γ_y` with `1/√η`, and virgin `Q_y` and `Q_limit` with `√η`. The local history at prescribed `γ` equals the unstabilized history at `√η γ`. At force `Q` it instead corresponds to the physical history at `Q/√η` where that equilibrium exists.
- S2 can apply a fixed change `A=diag(I6, √η I2)` to the element map. Its dual is `s=Aᵀ s_phys(A e)` and its tangent is `Aᵀ C_phys(A e) A`. This is algebraically S1 and retains its local mesh dependence. Scaling only the returned shear resultants gives `diag(I6,η I2) C_phys`, which is generally nonsymmetric. Replacing only the shear tangent block while retaining the unmodified residual fails differentiation. Keeping the physical strain untouched and adding a potential `−(1−η)K||γ||²/2` reproduces the elastic slope with an exact derivative, but yields negative tangent beyond sufficient plastic saturation and loses stable force equilibria. This counterexample is numerical evidence against that correction. A sound separated stabilization with physical input kinematics retained needs its own variational formulation and element-level work.
- S3 uses the physical profile and the existing element interpolations directly. The section constitutive response has no `L/h` dependence. Element locking remains a spatial-discretization question.

## Recoverable energy and backward-Euler work

`Ψ_e=Σ w σᵀD_e⁻¹σ/2` and `D_p=Σ w f_y α` for virgin initial histories. Under fixed mapping, `s_(n+1)·Δe=Σ w σ_(n+1)·Δε` and the backward-Euler identity is

```text
W_endpoint = ΔΨ_e + ΔD_p + 1/2 Σ w Δσᵀ D_e⁻¹ Δσ
```

The final term comes from endpoint integration of the elastic work. For trapezoidal work, the discrepancy from `ΔΨ_e + ΔD_p` is `−Σ w Δσ·Δε_p/2`. These identities use work-conjugate retained engineering stress and strain, with `σ_zz=0`. The test uses the local backward-Euler dissipation, distinct from elastic stored energy. No weighting beyond the physical thickness rule applies to the reported dissipation.
