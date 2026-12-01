# Task 01 — Stock Kratos plane-stress J2 diagnostic

## Verified observations

On 2026-12-01, the stock Kratos Multiphysics and Constitutive Laws Application
10.4.3 wheels imported successfully in `.venv-stock` on Windows 11 x64
(build 26300) with CPython 3.12.13. Structural Mechanics and its Linear Solvers
dependency were also at 10.4.3. The reference-only run reproduced
[`s235_reference_output.txt`](s235_reference_output.txt). The stock run completed
all 513 load increments with finite stresses. Both final executions exited
with code 0. The final stock log contained zero warnings, exceptions, or
plasticity iteration-limit messages. The stock interface used here provides
no per-increment local iteration count.

The registered law was
`SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises`. Each case used a fresh
clone initialized on a right `Triangle2D3`, with `Check` returning 0. The material
had $E = 210000$ MPa, $\nu = 0.30$, $f_y = 235$ MPa, `HARDENING_CURVE = 3`,
and `DENSITY = 0`. The baseline used `FRACTURE_ENERGY = 1000` N/mm and 1 mm
triangle legs. The strain vector was `(epsilon_x, epsilon_y, gamma_xy)`, with
engineering shear. The driver supplied total strain to the Cauchy response,
requested stress, and disabled the constitutive tangent. It started at
`STEP = 2` and held `NL_ITERATION_NUMBER = 1`. Each accepted increment called
`FinalizeMaterialResponseCauchy` once.

All 11 elastic controls passed before plastic loading. At `(0.0001, 0, 0)`,
the stock stress was `(23.076923076923077, 6.9230769230769225, 0)` MPa,
with $q = 20.5112178861$ MPa. The component difference from analytic
plane-stress elasticity was zero against the existing $10^{-6}$ MPa tolerance.
The controls made zero finalization calls.

### Baseline endpoints at total strain (0.002, 0, 0)

Stress units are MPa, and every stock and reference shear stress was zero.
The yield residual is $F = q - 235$. The final column is the largest absolute
component of stock minus backward Euler (BE) on the same $N$-increment strain ramp.

| $N$ | Stock $\sigma_x$ | Stock $\sigma_y$ | Stock $q$ | Stock $F$ | BE $\sigma_x$ | BE $\sigma_y$ | Max component difference |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 271.05506813 | 124.45363018 | 235.001635775 | +0.001635775 | 269.24711778 | 105.39186073 | 19.06176944 |
| 2 | 271.05506813 | 124.45363018 | 235.001635775 | +0.001635775 | 269.24711778 | 105.39186073 | 19.06176944 |
| 4 | 270.70798674 | 119.13715623 | 235.000205041 | +0.000205041 | 269.57251980 | 107.89774138 | 11.23941485 |
| 8 | 270.41727253 | 115.69248638 | 235.000012913 | +0.000012913 | 269.75717775 | 109.41687668 | 6.27560970 |
| 16 | 270.22455897 | 113.68761673 | 235.000000802 | +0.000000802 | 269.86202765 | 110.31669837 | 3.37091836 |
| 32 | 270.13333094 | 112.58420700 | 235.020155098 | +0.020155098 | 269.92298349 | 110.85366652 | 1.73054048 |
| 64 | 270.05549080 | 112.00854272 | 235.005020748 | +0.005020748 | 269.95414680 | 111.13238914 | 0.87615358 |
| 128 | 270.01982009 | 111.71696198 | 235.001252891 | +0.001252891 | 269.97008717 | 111.27609960 | 0.44086238 |
| 256 | 270.00278381 | 111.57022397 | 235.000312933 | +0.000312933 | 269.97815235 | 111.34911129 | 0.22111268 |

The maximum positive residual over all stock increments was 0.020433497 MPa
at increment 25 of the $N = 32$ run. The refined $N = 4096$ BE endpoint was
`(269.9857683332375, 111.41824369993145, 0)` MPa. Relative to that endpoint,
the largest component difference decreased from 13.03539 MPa to 0.15198 MPa
for stock and from 6.02638 MPa to 0.06913 MPa for matching BE, between $N = 1$
and $N = 256$. The $N = 4096$ result is a finite-increment approximation.

### Single-step sensitivity

Each perturbation started from virgin history and varied one input at a time.
Both returned precisely the baseline stock stress at the precision written to
the CSV. The matching BE endpoint was the same in all three cases.

| Case | Fracture energy (N/mm) | Triangle leg (mm) | Stock stress (MPa) | $q$ (MPa) | $F$ (MPa) | Max difference from BE (MPa) |
|---|---:|---:|---|---:|---:|---:|
| Baseline | 1000 | 1 | (271.05506813, 124.45363018, 0) | 235.001635775 | +0.001635775 | 19.06176944 |
| Fracture energy | 10000 | 1 | (271.05506813, 124.45363018, 0) | 235.001635775 | +0.001635775 | 19.06176944 |
| Geometry size | 1000 | 10 | (271.05506813, 124.45363018, 0) | 235.001635775 | +0.001635775 | 19.06176944 |

## Source verification and corrections

The upstream `v10.4.3` tag resolved to
`96bad120e292818e24589cb5edc5a1237c89c550`. Its registration uses the
three-component plane-stress von Mises yield surface and matching plastic
potential. Both derivatives use the same plane-stress projection, with
$q^2 = \sigma_x^2 - \sigma_x \sigma_y + \sigma_y^2 + 3\tau_{xy}^2$. [Registration](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/constitutive_laws_application.cpp#L107),
[law declaration](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/constitutive_laws_application.h#L327),
[yield surface](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/yield_surfaces/plane_stress_von_mises_yield_surface.h#L112),
[plastic potential](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/plastic_potentials/plane_stress_von_mises_plastic_potential.h#L101),
[projection matrix](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_utilities/advanced_constitutive_law_utilities.cpp#L1023).

- **Import dependency.** The two requested wheels initially produced
  `ModuleNotFoundError: No module named 'KratosMultiphysics.StructuralMechanicsApplication'`.
  The Constitutive Laws initializer imports that application, and its wheel
  metadata omits the dependency. Installing Structural Mechanics 10.4.3
  resolved the import and pulled in its declared Linear Solvers 10.4.3
  dependency. All Kratos packages came from stock wheels.
  [Constitutive Laws initializer](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/ConstitutiveLawsApplication.py#L3)
- **Properties creation.** The original driver also called
  `mp.CreateNewProperties(1)`. The reader creates absent properties and warns
  before overwriting an existing ID. The original run completed with 12 such
  warnings. Removing that call let the stock reader create ID 1 from the same
  JSON material block. The final baseline and sensitivity stresses reproduced
  the original run. This was the sole Python material-setup change. The driver
  also gained explicit control logging and per-increment CSV export, with the
  same BE calculation and control tolerances.
  [Material reader](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/kratos/utilities/read_materials_utility.cpp#L124)
- **Response and history.** The source confirms the elastic shortcut for
  `STEP = 1` and `NL_ITERATION_NUMBER = 1`, including for supplied strain.
  Cauchy calculation uses local copies of the history. Cauchy initialization
  of the response is empty and finalization recomputes and stores the accepted
  history. The supplied flags and API calls worked with the original driver.
  [Response calculation](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/small_strains/plasticity/generic_small_strain_isotropic_plasticity.cpp#L74),
  [response finalization](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/small_strains/plasticity/generic_small_strain_isotropic_plasticity.cpp#L298)
- **Perfect plasticity and tolerance.** Curve 3 keeps the initial threshold
  fixed at the supplied yield stress and sets the hardening slope to zero.
  The law accepts the elastic trial when $F$ is at or below
  `abs(1.0e-4 * threshold)`. The plastic loop uses the same one-sided
  stopping test, giving 0.0235 MPa here. The generic dissipation calculation
  still requires fracture energy and checks it against the reference
  characteristic length, the maximum distance from the reference triangle
  centroid to a vertex. The two legs tested give characteristic lengths of
  about 0.7454 and 7.4536 mm.
  [Curve enum](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_plasticity.h#L100),
  [fixed threshold](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_plasticity.h#L655),
  [yield stress initialization](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/yield_surfaces/von_mises_yield_surface.h#L125),
  [local correction and tolerance](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_plasticity.h#L179),
  [dissipation check](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_plasticity.h#L395),
  [characteristic length](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ConstitutiveLawsApplication/custom_utilities/advanced_constitutive_law_utilities.cpp#L199)

## Interpretation

- **Configuration.** The import exception and the property warnings came from
  setup. The corrected configuration passed `Check` and reproduced the
  analytical elastic stresses in every case. The lack of stress sensitivity
  over the two input perturbations is consistent with the fixed threshold and
  zero slope of curve 3.
- **Discrete integration.** The stock loop accumulates corrections along the
  flow direction as it changes through the local iterations. The projected BE
  update uses the flow direction at the final stress for the entire plastic
  increment. This accounts for a large component gap even with a small yield
  residual. For $N = 2$ the first increment is elastic, so both schemes enter
  the plastic correction at the same trial state as for $N = 1$. The maximum
  component difference approximately halves on each doubling from $N = 32$
  through $N = 256$.
- **Local tolerance.** The largest measured positive residual was inside the
  verified tolerance, including the rise in the endpoint residual at $N = 32$.
  The stopping test controls the yield residual. The stress components can
  differ along the yield locus by much more than 0.0235 MPa.
- **Persistent discrepancy.** Both sequences approach the refined BE endpoint
  over the tested range, and the same-$N$ gap continued to decrease. This
  strain path supplies no evidence of a persistent constitutive discrepancy
  or a stock bug.

## Unresolved questions and next action

The relative contributions of the local stopping tolerance and the flow
correction to the remaining component difference were not measured separately.
Convergence beyond $N = 256$, behavior under nonzero shear and changes in
loading direction, and tangent accuracy remain open.

The next justified action is to replay the source-verified local correction
at the stock and a tighter yield tolerance. First match the archived stock
history at the default tolerance, then compare both replay histories against
the same-$N$ BE solutions. This would isolate the effect of the stopping
criterion before judging whether the remaining differences merit further
investigation.

## Reproducibility

[`metadata.json`](../results/stock_s235/metadata.json) records the package
versions, environment, material and geometry, commands, and file hashes.
[`stresses.csv`](../results/stock_s235/stresses.csv) contains all 11 controls,
513 stock increments and the refined BE endpoint. The signed differences are
stock minus reference. [`run.log`](../results/stock_s235/run.log) includes the
preflight diagnostics and the complete final stdout and stderr.

```powershell
uv --no-cache venv --python 3.12 .venv-stock
uv --no-cache pip install --python .venv-stock\Scripts\python.exe KratosMultiphysics==10.4.3 KratosConstitutiveLawsApplication==10.4.3
uv --no-cache pip install --python .venv-stock\Scripts\python.exe KratosStructuralMechanicsApplication==10.4.3
uv --no-cache pip check --python .venv-stock\Scripts\python.exe
.\.venv-stock\Scripts\python.exe -u tests\test_upstream_s235.py --reference-only
.\.venv-stock\Scripts\python.exe -u tests\test_upstream_s235.py --csv results\stock_s235\stresses.csv
```
