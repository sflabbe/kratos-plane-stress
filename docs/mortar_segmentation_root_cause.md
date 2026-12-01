# Task G01a · Exact mortar segmentation causal diagnosis

The three archived area defects have two upstream triggers. G01 retains a
numerically duplicate corner. G02 and G03 accept false point intersections
between collinear edges. A degenerate G03 cell also exposes a separate
quadrature failure in Heron's area formula. The diagnosis uses the pinned
Kratos v10.4.3 source at `96bad120e292818e24589cb5edc5a1237c89c550` and the
existing Debian WSL2 Release installation with GCC 13.3.0.

## What the archive measures

| Unit of observation | Count |
|---|---:|
| Independent analytical fixtures | 3 |
| Geometry configurations including cyclic permutations, exchange, rigid transforms and plane separation | 408 |
| Geometry configurations with a failed analytical area check | 65 |
| Geometry configurations with a non-finite quadrature total | 18 |
| Measurement rows after both belonging specializations and all three integration orders | 2,448 |

A configuration is identified by the fixture, the two cyclic shifts, the
exchange flag, the coordinate frame and the plane separation. The six rows
per geometry are repeated measurements on the same input. The counts
describe the constructed sweep and supply no estimate of contact failure
rates in service. The Task 03a and C01a results are preserved.
[Task 03a CSV](../results/mortar_segmentation/comparison.csv) ·
[C01a wheel findings](stock_shell_contact_findings.md)

The targeted Windows wheel check reused the C01a `measure_geometry`
helper at order 2 on four rows from the archive. It returned the original
weight totals of 0, 3.125 and 65.1666666667 mm² for G01, G02 and G03.
The cyclic G03 variant returned a non-finite total. The Python cell-area
API also returned NaN on that variant because it sums `Triangle3D3::Area()`.
The 98.5 mm² direct-area measurement in Task 03a uses cross products.
[Targeted wheel observations](../results/mortar_segmentation_root_cause/windows_wheel_check.json)

## Structural counterfactual

In a temporary copy of `normal_partial_overlap`, the connectivity of
slave element 4 alone changed from `6 8 7` to `8 7 6`. The original deck
and geometry, physical normals, material, loading, restraints and contact
settings were preserved. The observer checked the four pairs before
solver initialization, then ran the original `MainKratos.py` and
`StructuralMechanicsAnalysis` with the unmodified installed Core.

| Slave / master element | Original raw area (mm²) | Cyclic copy cell area and weight total (mm²) | Positive finite order-4 weights |
|---|---:|---:|---:|
| 3 / 1 | 31.25 | 31.25 | 18 |
| 3 / 2 | 6.25 | 6.25 | 6 |
| 4 / 1 | 6.25 | 6.25 | 6 |
| 4 / 2 | 3.125 | 6.25 | 6 |
| Total | 46.875 | 50 | 36 |

The smallest weight was approximately 0.6871983978 mm². The assembled
system had 48 equations and no free DOFs. The solver reported convergence
in one iteration at each of four steps. At t=1 the slave Z contact
resultant was +10 N and the master and slave Z reactions were +10 and
−10 N. The final physical gap was −0.1 mm. The reaction and reaction
moment components satisfied the original absolute tolerance of
`1e-5 N` or `N mm`, and the equal and opposite reactions satisfied
force balance. The displacement criterion printed a NaN absolute norm
on the fully prescribed system. Its ratio was zero and passed the
criterion. Reaction balance provides the direct equilibrium check for
this case.
[Counterfactual data](../results/mortar_segmentation_root_cause/counterfactual.json) ·
[Solver log](../results/mortar_segmentation_root_cause/counterfactual.log) ·
[Pinned convergence criterion](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/StructuralMechanicsApplication/custom_strategies/custom_convergencecriterias/residual_displacement_and_other_dof_criteria.h#L136-L178)

The outcome isolates ordered segmentation as the blocker to assembly in
the original case. The cyclic copy is a diagnostic control.

## Controlled experiments

The experiment executable links an instrumented copy of the exact
segmentation translation unit with the operational Core for dependencies.
The instrumented stock copy reproduced the archived cells, quadrature,
and totals on the eight selected rows. Each experiment uses the original
coincident order-2 G01/G02/G03 geometries and the cyclic G03 variant with
slave shift 1 and master shift 2. Each runs with both `TBelong` values.
The traces include projected coordinates, inside flags, edge parameters,
duplicate comparisons, polygon vertices and belonging codes, angle
indices, cell admission flags, areas, and quadrature points and weights.
[Raw comparison](../results/mortar_segmentation_root_cause/comparison.csv) ·
[Stage trace](../results/mortar_segmentation_root_cause/trace.log)

The table gives direct area and weight total in mm². Results agree between
the two specializations. A dagger marks a finite total that still includes
zero individual weights.

| Isolated change | G01 cell / weight | G02 cell / weight | G03 cell / weight | Cyclic G03 cell / weight |
|---|---:|---:|---:|---:|
| Stock | ≈0 / 0† | 3.125 / 3.125† | 65.1667 / 65.1667† | 98.5 / NaN |
| Duplicate distance only, `1e-15 → 1e-14 mm` | 14.0625 / 14.0625 | 3.125 / 3.125† | 65.1667 / 65.1667† | 98.5 / NaN |
| Parallel determinant guard only | ≈0 / 0† | 6.25 / 6.25 | 98.5 / 98.5† | 98.5 / 98.5 |
| Cross-product quadrature Jacobian only | ≈0 / ≈0 | 3.125 / 3.125 | 65.1667 / 65.1667† | 98.5 / 98.5† |
| Duplicate distance and parallel guard | 14.0625 / 14.0625 | 6.25 / 6.25 | 98.5 / 98.5 | 98.5 / 98.5 |

The combined control gave a single positive-area cell for each TRI3
geometry and two for each QUAD4 geometry. All individual weights in those
eight rows were finite and positive. Its two experimental thresholds are
diagnostic settings.

### G01 · A duplicate corner enters the angular fan

`PushBackPoints` accepts the master corner at (10, 10) mm. In the
projected plane, `ComputeClippingIntersections` then supplies the same
corner from an edge pair at a distance of `1.7763568394e-15 mm` from the
existing point. `CheckPoints` uses an absolute `1e-15 mm` comparison,
so both enter the list. In the returned global vertices the two copies
are about `4e-15 mm` apart.

The first angular axis in slave-local coordinates has norm 0.75. The
almost coincident vertex is a later ray. `AnglePoints` normalizes this
roundoff-sized ray, which is placed between the two legitimate rays
at angles 0 and approximately 0.464 radians. The fan therefore uses
the duplicate in both cells and drops the real triangle between the
two legitimate rays. Its two cell areas are `6.66e-15` and `3.33e-15 mm²`.
The duplicate-only change removes that ray and restores the area with the
original sorter. In `TBelong=true`, the surviving master vertex retains
code 5 and the true edge intersections remain 21106 and 2106. Reducing
the effect to the duplicate decision confirms the cause for this fixture.
[Pinned point comparison and angle normalization](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/kratos/utilities/exact_mortar_segmentation_utility.h#L512-L546) ·
[Pinned angular fan](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/kratos/utilities/exact_mortar_segmentation_utility.cpp#L1375-L1576)

### G02 and G03 · Collinear edges create false point intersections

In G02 the top slave and master edges are physically collinear. Their
projected determinant is approximately `−1.42e-14 mm²`, outside the
fixed `1e-15` determinant cutoff in `Clipping2D`. The division returns
parameters 0.25 and 0.25 and admits a spurious vertex at (7.5, 10) mm.
`TBelong=true` encodes it as edge intersection 21216. Its ray sorts just
ahead of the true corner (5, 10), at angles equal to roundoff, and leaves
one 3.125 mm² cell and one essentially collinear cell. That candidate is
well separated from the accepted vertices and survives the duplicate-only
control. The parallel-only control rejects it and restores one 6.25 mm²
cell, retaining the two genuine node codes 4 and 1 and edge code 10106.

For the original G03 ordering, a collinear bottom-edge pair similarly
produces a determinant of approximately `+2.13e-14 mm²` and parameters
of one third. This inserts a false vertex at (6.8166667, 0) mm. The
original fan also contains a duplicate boundary endpoint, and the
centroid check rejects a cell from the faulty fan. The parallel-only
control restores the area and still returns a zero-area cell from the
remaining duplicate. The combined control removes both artifacts. The
experiment's determinant guard used `8 ε ||u|| ||v||`, with length
vectors `u` and `v` and an area-valued result. The existing clipping
parameters were held fixed.
[Pinned clipping decision](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/kratos/utilities/exact_mortar_segmentation_utility.h#L445-L487)

### G03 cyclic variant · Heron's formula propagates a degenerate cell

With cyclic shifts (1, 2), a collinear edge pair has determinant
`−1.42e-14 mm²` and parameters 0.5 and 0.5. Its false midpoint extends
the fan by one triangle with vertices (10, 10), (0.15, 10) and (5.15, 10)
mm. Two real cells contribute 49.25 mm² each. The third has zero cross-product
area, yet `Triangle3D3::DeterminantOfJacobian` returns NaN through
`2 * Area()`. The difference of nearly equal side lengths in Heron's
formula makes that calculation sensitive to rounding at zero area.
Replacing only the quadrature Jacobian with the cross-product norm retains
all three cells and changes the third cell's three weights from NaN
to zero. That proves a separate numerical failure in the area-to-weight
path. Rejecting the false intersection instead removes the degenerate
cell and recovers six strictly positive weights with the existing
Jacobian.
[Pinned quadrature path](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/kratos/utilities/exact_mortar_segmentation_utility.cpp#L979-L1020) ·
[Pinned Heron formula](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/kratos/geometries/triangle_3d_3.h#L502-L511)

## Proposed minimal correction and limits

1. Make duplicate matching in `PushBackPoints` and
   `ComputeClippingIntersections` use a distance tolerance derived from
   projected local edge lengths and floating-point roundoff. Prefer the
   existing accepted vertex on a duplicate so its belonging code
   survives. Test the default and non-default zero-tolerance factors.
2. Scale the `Clipping2D` parallel determinant test to the edge length
   product. Keep the segment parameter tolerance dimensionless. Let the
   accepted endpoints supply vertices for overlapping collinear edges.
   Preserve the node and directed edge codes used by the derivative
   routine. [Pinned derivative consumer](https://github.com/KratosMultiphysics/Kratos/blob/96bad120e292818e24589cb5edc5a1237c89c550/applications/ContactStructuralMechanicsApplication/custom_utilities/derivatives_utilities.cpp#L939-L961)
3. Keep the existing fan for the first production review. Use a
   local orientation error bound for numerical degeneracy if the broader
   tests still return collinear cells. A reliable quadrature Jacobian and
   direct area measure based on the cross product can be reviewed
   independently for thin valid cells. Avoid a fixed area cutoff.

The experiments support the two candidate-filtering changes on the
selected planar geometries. The first angular axis being nearly zero was
rejected for the original G01 trace. A near-zero later ray is part of the
observed failure. A separate sorter defect for valid distinct vertices,
scale sensitivity, mixed geometry and derivative regressions remain
unqualified by this focused diagnosis. The temporary duplicate setting
is insufficient as a general correction.

## Upstream review and reproduction

Upstream master was `b4e99e6f17599fe48ce0da10ae29be21477cab11` when checked.
The utility header matched the pin byte for byte. The two differing
source lines are both 2D projection calls. The 3D clipping, duplicate,
ordering and quadrature code matched, and master still uses Heron's
formula in `Triangle3D3::Area()`. GitHub issue and PR searches for
`ExactMortarIntegrationUtility` and `mortar segmentation` found the
projection hotfix and modernization changes, with no equivalent fix
identified in those results.
[Master snapshot](https://github.com/KratosMultiphysics/Kratos/tree/b4e99e6f17599fe48ce0da10ae29be21477cab11) ·
[2D projection change](https://github.com/KratosMultiphysics/Kratos/commit/62f4efcac06ce8bec63e81b403f49ddbe58bf75a) ·
[Projection hotfix](https://github.com/KratosMultiphysics/Kratos/pull/4422) ·
[Modernization](https://github.com/KratosMultiphysics/Kratos/pull/13589)

The self-contained Python draft follows `kratos/tests/test_exact_integration.py`.
It reproduced four failures on unmodified Core, including the cyclic
G03 variant. The native diagnostic supplies the `TBelong=true` coverage.
`KRATOS_BUILD_TESTING` stayed disabled.
[Draft Core regression](../tests/mortar_segmentation/upstream_test_exact_integration.py) ·
[Stock draft test log](../results/mortar_segmentation_root_cause/upstream_draft_stock.log)

In Debian, with the Task 03a installation and the workspace available:

```bash
task_root="$HOME/task03a-kratos-v10.4.3"
ws=/mnt/c/Users/sflab/kratos-plane-stress
cd "$task_root/kratos-plane-stress"
source scripts/env.sh
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
export PYTHONPATH="$ws:$PYTHONPATH"
cd "$ws"
python3 -X faulthandler -u -m tests.mortar_segmentation.counterfactual .build/counterfactual-g01a.json
python3 -m unittest -v tests.mortar_segmentation.upstream_test_exact_integration
bash tests/mortar_segmentation/run_trace_experiment.sh "$task_root/Kratos" "$task_root/kratos-plane-stress/.build/install" "$task_root/g01a-reproduction"
```

The runner compiles copies with GCC 13.3, `-std=c++20 -O3 -DNDEBUG` and
OpenMP. The installed Core fingerprint before and after the experiments
matched Task 03a. The upstream checkout remains clean at the pin on
`experiment/mortar-segmentation-cause`. The earlier local bugfix branch
also points at the pin.
[Experiment metadata](../results/mortar_segmentation_root_cause/metadata.json)
