# Task 02 — Integration scheme of stock Kratos plane-stress J2

The stock law reaches its local yield tolerance on the tested paths, but its
finite-increment update does not generally satisfy the backward-Euler flow
equation. For the single-step S235 case, tightening the replay to a zero yield
residual at floating-point precision leaves a 19.06130 MPa stress-component
gap from exact projected backward Euler (BE). The stock update and BE both
approach the refined solution as the prescribed strain increments get smaller.

## Source and replay

The source was inspected at Kratos v10.4.3 commit
`96bad120e292818e24589cb5edc5a1237c89c550`. The registered law pairs the
plane-stress von Mises yield surface and plastic potential. The projection
matrix gives the expressions below for physical shear stress $\tau$ conjugate
to engineering shear strain $\gamma_{xy}$.

$$
q=\sqrt{\sigma_x^2-\sigma_x\sigma_y+\sigma_y^2+3\tau^2},
\qquad
g=\frac{(\sigma_x-\sigma_y/2,\ \sigma_y-\sigma_x/2,\ 3\tau)}{q}.
$$

[Law declaration](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/constitutive_laws_application.h#L327),
[yield surface](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/yield_surfaces/plane_stress_von_mises_yield_surface.h#L112-L190),
[plastic potential](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/plastic_potentials/plane_stress_von_mises_plastic_potential.h#L101-L113),
[projection matrix](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_utilities/advanced_constitutive_law_utilities.cpp#L1023-L1034).

Curve 3 fixes the threshold at $f_y$ and the hardening slope at zero. With
associated flow, the integrator's plastic denominator reduces to
$1/(g^T Dg)$, where $D$ is the elastic plane-stress stiffness. The trial is
$D(\varepsilon_{n+1}-\varepsilon_n^p)$, using plastic strain from the last
committed state. The replay applies these corrections with the current
stress and recomputes $q$ and $g$ after each correction.

$$
F=q-f_y,\qquad
\delta\lambda=\max(0,F/(g^T Dg)),\qquad
\delta\varepsilon^p=\delta\lambda\,g,\qquad
\sigma\leftarrow\sigma-D\,\delta\varepsilon^p .
$$

The replay accumulates $\delta\varepsilon^p$ and uses the one-sided test
$F\leq|t f_y|$ for both the initial trial and the corrected stress.
The stock relative tolerance is $t=10^{-4}$ (0.0235 MPa). The fresh wheel
driver evaluates the Cauchy response and finalizes once per accepted
increment. The source finalization repeats the calculation and commits the
history. Correction counts in the CSV come from the Python replay and count
updates per integration. The stock stress API exposes no local count. The
replay raises if the source's default budget of 101 update attempts is
exhausted. No increment exhausted it.
[Correction loop](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_plasticity.h#L177-L212),
[fixed threshold](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_plasticity.h#L655-L668),
[denominator](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_plasticity.h#L971-L992),
[Cauchy trial](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/small_strains/plasticity/generic_small_strain_isotropic_plasticity.cpp#L105-L157),
[finalization](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/small_strains/plasticity/generic_small_strain_isotropic_plasticity.cpp#L298-L362).

## Wheel agreement and load paths

The replay matched **all 511 S235 baseline increments** from Task 01 within
**$5.6844\times 10^{-14}$ MPa** in every stress component. The archive's two
single-step fracture-energy and geometry checks also matched, for 513
archived increments in total. The 20 fresh stock-wheel runs contributed
1,365 increments, with a worst replay discrepancy of
**$1.7053\times 10^{-13}$ MPa** on the nonproportional path. Each fresh case
started virgin with the Task 01 S235 material and passed the uncommitted
mixed-strain elastic control. The wheel run emitted zero warnings or
iteration-limit messages.

| Load path | Total-strain targets in $(\varepsilon_x,\varepsilon_y,\gamma_{xy})$ | Number of increments $N$ |
|---|---|---|
| Constrained uniaxial strain (S235) | (0.002, 0, 0) | 1, 2, 4, 8, 16, 32, 64, 128, 256 |
| Pure shear | (0, 0, 0.004) | 1, 4, 16, 64, 256 |
| Equal biaxial tension | (0.0015, 0.0015, 0) | 1, 4, 16, 64, 256 |
| Mixed normal and shear | (0.002, −0.0003, 0.0015) | 1, 4, 16, 64, 256 |
| Nonproportional | (0.002, 0, 0), then (0.0014, 0.0012, −0.003) | 2, 4, 16, 64, 256 |

Prescribed total strain is linear on each leg. The nonproportional run
commits both legs without resetting history and subdivides each leg into
$N/2$ increments. The modal BE comparison uses the same strain states for
each run. A separate $N=4096$ modal calculation provides a refined reference
for each path.

## Yield tolerance sweep

The single-step S235 results below have $\tau_{xy}=0$. Correction counts are
from the replay. The remaining distance from BE for every tested tolerance
is approximately 19.06 MPa.

| Method or relative tolerance | $\sigma_x$ (MPa) | $\sigma_y$ (MPa) | $F$ (MPa) | Corrections | Max component gap from BE (MPa) |
|---|---:|---:|---:|---:|---:|
| Measured stock | 271.05506813 | 124.45363018 | $1.63577\times10^{-3}$ | — | 19.06176944 |
| Replay $10^{-4}$ | 271.05506813 | 124.45363018 | $1.63577\times10^{-3}$ | 2 | 19.06176944 |
| Replay $10^{-6}$ | 271.05320251 | 124.45316197 | $3.20199\times10^{-10}$ | 3 | 19.06130124 |
| Replay $10^{-8}$ | 271.05320251 | 124.45316197 | $3.20199\times10^{-10}$ | 3 | 19.06130124 |
| Replay $10^{-10}$ | 271.05320251 | 124.45316197 | $3.20199\times10^{-10}$ | 3 | 19.06130124 |
| Replay $10^{-12}$ | 271.05320251 | 124.45316197 | 0 | 4 | 19.06130124 |
| Modal BE | 269.24711778 | 105.39186073 | $2.84217\times10^{-14}$ | — | 0 |

The tightest replay moved the single-step stock stress by at most
0.00186562 MPa. A separate run at **absolute** tolerance $10^{-10}$ MPa
also took four corrections and produced the same stresses to the digits
shown. Across all baseline increments, tightening the relative tolerance
from $10^{-4}$ to $10^{-12}$ increased cumulative corrections from 237 to
502 and reduced the maximum plastic $|F|$ from 0.02043350 MPa to
$2.02107\times 10^{-10}$ MPa. The largest stress shift across the baseline
was 0.02301702 MPa, at increment 30 of $N=32$. At $N=256$ the endpoint gap
from matching BE was 0.221113 MPa for measured stock and 0.220986 MPa for
the tightest replay.

## Complete backward-Euler equations

For each history we reconstructed the plastic increment from consecutive
stress and strain values. The first state was zero stress and zero strain.
On plastic increments, the fitted multiplier is the Euclidean least-squares
coefficient of the final flow direction.

$$
\Delta\varepsilon^p=\Delta\varepsilon-D^{-1}\Delta\sigma,\qquad
\lambda_{\rm fit}=\frac{\Delta\varepsilon^p\cdot g_{\rm final}}{g_{\rm final}\cdot g_{\rm final}},
\qquad r_{\rm flow}=\Delta\varepsilon^p-\lambda_{\rm fit}g_{\rm final}.
$$

This reconstruction uses measured stock stresses for the stock rows. It
tests the final-state flow equation independently of the replay's
accumulated plastic strain. The angle is Euclidean in the three engineering
strain coordinates. For the tensor norm we complete each plastic strain
vector $v=(v_x,v_y,v_\gamma)$ with $v_{zz}=-v_x-v_y$ by J2 isochoric flow
and $v_{xy}=v_\gamma/2$. This gives the three-dimensional Frobenius norm
$\sqrt{v_x^2+v_y^2+(v_x+v_y)^2+v_\gamma^2/2}$. Both norms use the
same fitted residual. Each relative norm divides by the corresponding norm
of $\Delta\varepsilon^p$. Elastic increments are excluded from relative flow
statistics.

| Single-step S235 method | $\lambda_{\rm fit}$ | Euclidean $\lVert r_{\rm flow}\rVert$ | Relative Euclidean | Angle (°) | Tensor $\lVert r_{\rm flow}\rVert$ | Relative tensor |
|---|---:|---:|---:|---:|---:|---:|
| Measured stock | 0.00100765532 | $1.58153\times10^{-4}$ | 0.17369446 | 10.00269 | $2.29500\times10^{-4}$ | 0.20177533 |
| Replay $10^{-12}$ | 0.00100766520 | $1.58155\times10^{-4}$ | 0.17369470 | 10.00271 | $2.29502\times10^{-4}$ | 0.20177524 |
| Modal BE | 0.00094241555 | $1.44065\times10^{-19}$ | $1.64401\times10^{-16}$ | $5.71773\times10^{-15}$ | $1.44701\times10^{-19}$ | $1.25367\times10^{-16}$ |

All fitted multipliers on measured plastic increments were positive and
the maximum measured plastic $|F|$ was 0.02043350 MPa. Across the modal BE
rows, the maximum plastic $|F|$ was $8.53\times10^{-14}$ MPa and the maximum
relative Euclidean and tensor flow residuals were $4.74\times10^{-14}$ and
$4.50\times10^{-14}$, respectively. All BE plastic multipliers were positive.
Pure shear and equal biaxial tension provide fixed-flow-direction controls.
Their measured stock stresses matched BE within $2.0\times10^{-13}$ MPa
over all increments and their measured plastic flow residuals were zero.

The stock loop sums increments along different local flow directions. The
finite-increment BE equation requires the total plastic increment to be
parallel to the final direction. The S235 angle and tensor residual show
that tightening the yield tolerance does not satisfy this equation. The
fresh stock runs show the same distinction for mixed and nonproportional
loading. For example, the single-step mixed stock relative tensor residual
was 0.21824, and the second increment of the two-step nonproportional run
gave 0.29537.

## Refinement and decision

The table gives endpoint distances in the maximum-component norm. The
coarsest runs use $N=1$ except for the nonproportional run, which uses
$N=2$. The refined target uses the same path with $N=4096$ BE increments.

| Path | Stock vs matching BE, coarsest → 256 (MPa) | Stock vs refined BE, coarsest → 256 (MPa) | Matching BE vs refined BE, coarsest → 256 (MPa) | Max stock relative Euclidean flow residual, coarsest → 256 |
|---|---:|---:|---:|---:|
| S235 | 19.06177 → 0.22111 | 13.03539 → 0.15198 | 6.02638 → 0.06913 | 0.173694 → 0.001679 |
| Mixed | 21.38288 → 0.23310 | 14.80580 → 0.16685 | 6.57708 → 0.06625 | 0.136583 → 0.001286 |
| Nonproportional | 24.11701 → 0.40497 | 65.94511 → 0.97389 | 41.82810 → 0.61428 | 0.173694 → 0.003359 |

**Decision.** The stock update is yield-consistent to its local tolerance
on the paths tested. It generally fails the exact finite-increment BE
flow equation, including after removing the observable yield residual in
the replay. The refinement trends are consistent with both schemes
approaching the same continuous constitutive response on these paths. The
refined target has a finite step size, and the stock tolerance permits
small exterior trials to be accepted elastically. The experiments
therefore establish behavior over the tested refinement range. They
provide no basis to classify the different scheme as a bug by itself.

## Reproduction

The recorded environment was CPython 3.12.13 on Windows 11 x64 using the
Task 01 `.venv-stock` environment and stock v10.4.3 wheels. The replay and
modal reference themselves require only the Python standard library.
The [Task 01 setup](stock_s235_findings.md#reproducibility) gives the wheel
installation commands.

```powershell
.\.venv-stock\Scripts\python.exe -u -m verification.stock_replay
.\.venv-stock\Scripts\python.exe -m unittest -v tests.test_stock_replay tests.test_reference tests.test_canonical_inputs
```

The seven new regressions and four existing reference and canonical-input
tests passed, including the fresh stock-wheel test. The
[`comparison.csv`](../results/stock_replay/comparison.csv) contains 13,146
rows. Each increment has a measured stock row, a modal BE row and one row
for each of the five replay tolerances. `delta_matching_be_inf_mpa` uses BE at
the same strain increment and resolution. `delta_refined_be_inf_mpa` uses the
aligned strain state from the finer history. The
[`metadata.json`](../results/stock_replay/metadata.json) records the source
commit, environment, material, per-run wheel comparisons and LF-normalized
SHA-256 hashes.
