# Task 06b structural benchmark findings

The fixed-step primary campaign completed 48 of 48 linear-shell runs with
5 to 175 free degrees of freedom. Ten standalone examples and the 15 prior
regression launchers passed. Additional coarse-step runs exposed bounded
nonconvergence. Refining the prescribed rotation history gave complete runs
on all three strip meshes in each family. Of 295 runs including warm-ups and
cost repetitions, 19 coarse-step runs rejected an increment. All 53,030
evaluated dimensional checks met their predefined limits. The largest
accepted force and moment imbalances across the verification runs were
1.16e-9 of Fy and 7.53e-10 of Fy L. Replaying all observed layers against the
independent discrete return gave maximum stress errors of 1.22e-10 MPa for P
and 2.17e-6 MPa for C. [Case and outcome inventory](../results/structural_benchmarks/runs.csv)
[Regression log index](../results/structural_benchmarks/baseline_regression.log)
[Canonical execution logs](../results/structural_benchmarks/examples/)

## Environment and acceptance

The actual loaded application libraries and Core matched the hashes from
06a.1 at Kratos v10.4.3, source pin
`96bad120e292818e24589cb5edc5a1237c89c550`. The mapped shell constitutive library
exports the fused projected PK2 response. Core is the stock binary. The pinned
source checkout already carried local mortar changes. Its status was recorded
before and after the task. The Debian WSL2 Release build uses GCC 13.3,
`-O3 -DNDEBUG -fopenmp -funroll-loops`, Python 3.13.5 and one OpenMP thread
on a Ryzen 9 9950X3D. [Loaded-library provenance](../results/structural_benchmarks/metadata.json)

The elastic control E is `LinearElasticPlaneStress2DLaw`. P and C use projected
and constrained 3D J2 with H = 0. S uses stock plane-stress J2 with
`HARDENING_CURVE=3`, `FRACTURE_ENERGY=1000` and its default second-order
numerical tangent. All use E = 210000 MPa, Poisson ratio 0.3 and yield stress
235 MPa where applicable. The upstream wrapper keeps transverse shear elastic.
The first accepted step is elastic, accommodating the stock law's first
predictor without changing process information. CSDSG3 uses three surface
points. MITC4 uses four surface points with EAS and MITC shear tying.

The main comparison uses the inherited static analysis lifecycle, the stock
Newton strategy, the block builder and Skyline LU. Newton rebuilds the tangent,
uses at most 35 iterations and tests relative residual and absolute residual
per free DOF at 1e-8. Each case applies matched commands across laws. The
reaction and residual observers use the same criterion and Skyline
implementations through thin wrappers. No adaptive increments or line search
were used. When a step failed, the verification driver recorded the attempted
command and halted before commitment. The dimensional thresholds were recorded
before the final campaign. [Definitions](../results/structural_benchmarks/benchmark_definitions.json)
[Thresholds](../results/structural_benchmarks/acceptance_metrics.json)
[Dimensional check rows](../results/structural_benchmarks/structural_acceptance.csv)

## Membrane M01F, M01 and M01S

The 40 × 20 × 2 mm membrane fixes out-of-plane motion and rotations. The left
edge has zero axial displacement and one left corner anchors transverse
translation. M01F applies a constant right-edge axial traction. M01 and M01S
use one axial cell and impose its axial extension. This permits transverse
equilibrium while removing the zero-stiffness redistribution mode between
serial segments at the perfect-plastic plateau. Membrane refinement varies
the number of transverse cells for this displacement-controlled case and
varies both in-plane spacings for the elastic force control.

At 6110 N, the elastic response is 0.0290952 mm axial displacement,
−0.00436429 mm contraction and 152.75 MPa axial stress. Transverse stress is
at roundoff. For M01, the axial stiffness is EA/L = 210000 N/mm and the
experimental plateau and analytical first-yield force are both 9400 N.
The projected solution unloads to approximately zero force at 0.0805714 mm
permanent extension and −0.0201429 mm permanent contraction. It reloads to
235 MPa and resumes plastic flow. The uniaxial reference sets the lateral
elastic strain to −νσ/E and the transverse plastic increment to minus half
the axial plastic increment. Layer stresses and nodal equilibrium independently
give the same force after multiplying the stress by 40 mm².

M01S reverses complementary shear tractions while the prescribed axial
extension increases, then partly unloads. The homogeneous mixed-control
reference enforces transverse stress zero and the prescribed shear stress.
On the yield surface it solves σx = ±√(fy² − 3τ²) and obtains the associated
plastic increment from the imposed axial strain. The fixed drilling and
element discretization in the structural case give a persistent difference
from that homogeneous shear idealization. At 64 subdivisions per segment the
projected final reaction is 1659.51 N in MITC4 and 2558.55 N in CSDSG3. The
homogeneous reference therefore serves as a diagnostic and the matched-mesh
fine steps serve as the structural comparison for M01S. At the same refinement,
the stock and projected transverse contractions differ by about 0.0000715 mm
in MITC4 and 0.0000558 mm in CSDSG3. The observed local P/C layers independently
replay their actual committed strains. [Membrane comparisons](../results/structural_benchmarks/membrane_comparison.csv)
[Increment refinement](../results/structural_benchmarks/load_increment_refinement.csv)

## Cylindrical bending B01 and combined loading B02

The 40 × 10 × 2 mm strip restrains transverse translation, rotation about x,
and drilling, which enforces zero transverse and twist strain and curvature
in the ideal cylindrical section. The root fixes axial displacement,
transverse deflection and the rotation about y. The end rotation is imposed
and the interior rotations, axial translations and out-of-plane translations
follow from equilibrium. B01 applies zero axial load. B02 adds a signed
right-edge axial traction. Neither case treats the section as a uniaxial
stress beam. At the B01 peak, a surface transverse stress of roughly
124 MPa accompanies the constrained bending.

For elastic bending, let Dp = E/(1−ν²). A layer at z has εx = ε0 + zκ and
εy = γxy = 0. The fiber outer-yield curvature is
2fy/[h Dp √(1−ν+ν²)] = 0.00114571/mm. The total moment at yield is
b Dp (h³/12) κy = 1762.64 N mm. The independent reference integrates the
three-component modal backward-Euler response over top-to-bottom Simpson
points with a separate committed state at each point. It sums b w σx
for force and b w z σx for total moment. For B02 it solves the axial equilibrium
equation by bisection for ε0 at every prescribed curvature, then commits the
found layer strains. Section moments per unit width are reported separately
from total moments. The 257-point independent B01 integration approximates
the continuous-thickness response for the given discrete loading path.

The projected B01 end moment was 2442.12 N mm at 1.75κy and 2681.96 N mm
at 2.4κy. The two outer points yielded first, then the ±h/4 points yielded.
The center stayed elastic. The root moment balances the applied end
moment. The measured tip deflection reached −2.19977 mm. During elastic
unloading, interpolation of adjacent accepted equilibria at zero moment
gave residual curvature 0.00100644/mm and tip deflection −0.80515 mm.
Reloading resumed flow. Curvature minima and maxima from the actual committed
layers test uniformity along the strip, including its end cells.

B02 at +940 N and 1.75κy developed 2321.73 N mm and 0.0122266 mm axial
extension. At this step the +1, +0.5 and −1 mm points had yielded while the
center and −0.5 mm points remained elastic. At the matched native section
replay the derivative of total axial force with respect to curvature was
−745738 N mm, matching the independently differentiated section response.
Unloading removed the active coupling and the subsequent reversal
redistributed it. The −564 N end state gave −1981.42 N mm and −0.00333272 mm
axial extension. [B01 history and resultants](../results/structural_benchmarks/bending_comparison.csv)
[B02 history and resultants](../results/structural_benchmarks/combined_membrane_bending.csv)
[Committed layer counts and extrema](../results/structural_benchmarks/material_history_checks.csv)

## Transverse plate P01

The 60 × 60 × 2 mm square uses simply supported straight edges. Boundary w
and tangential slopes are zero, the normal bending rotation remains free,
and the in-plane DOFs are held at zero for the symmetric small-deflection
plate. The fixture integrates the sinusoidal pressure with regular lumped
nodal weights. It resolves a nonuniform bending, twisting and shear field.
For pressure amplitude q and k = π/L, the simply supported Kirchhoff
single-mode center deflection is q/(4 D k⁴), where
D = Eh³/[12(1−ν²)]. The unstabilized Mindlin contribution q/[2 k²(5/6)Gh]
is recorded separately. The actual wrapper has mesh-dependent shear
stabilization, and the nodal load quadrature changes with mesh.

At the finest 12 × 12 grid under 0.528628 MPa, elastic center deflections
were 0.116339 mm (MITC4) and 0.114552 mm (CSDSG3), within 1.8% and 0.23% of
the 0.114290 mm Kirchhoff result. On the baseline MITC4 mesh, the first
accepted plastic step had 24 yielded points at amplitude 1.38765 MPa, all
in the central region. At 1.61232 MPa and 2292.18 N of applied load,
96 outer-fiber points had yielded in 48 sections and the central deflection
was 0.372585 mm. The yielded region expanded beyond the central band while
interior thickness points stayed elastic. On release to zero pressure,
residual deflections were 0.0126056 mm (MITC4) and 0.0095224 mm (CSDSG3).
The 4, 8 and 12 cell meshes give a bounded refinement study of both elastic
and plastic deflection. They retain a difference in residual deflection.
The chosen pressure is within a reproducible partially plastic regime.
[Plate response](../results/structural_benchmarks/plate_comparison.csv)
[Spatial refinement](../results/structural_benchmarks/mesh_refinement.csv)

## Equilibrium, convergence and costs

Global balance includes applied loads and support reactions, plus force lever
arms about the reference origin for the linear family and the current origin
for the corotational family. The step trace reports separate translational and
rotational increment norms. Kratos' scalar solver residual uses a mixed force
and moment coordinate norm. It is supplemented with dimensioned global
force and moment balance.

The matched B01 MITC4 history required 168 linear solver calls for each law.
B02 took 63 P and C calls and 64 S calls. At a selected B02 active increment
with the same accepted flowing layer pattern as the preceding step, the P
residual fell from 4697.3 to 58.28, 3.234, 0.00744 and 4.32e-8. The late
corrections in this increment are consistent with a rapidly convergent local
branch. Intermediate layer activity was not recorded. No global convergence
order is assigned. B01 with four subdivisions per segment rejected during
reloading. At nominal steps, two finer bending meshes also failed early or
during reload. At 64 subdivisions per segment both B01 and B02 completed on
the 2 × 1, 4 × 1 and 8 × 2 cell meshes for both families. This separates the
large changed-constraint predictor from spatial differences on the accepted
path. Trial exceptions in the rejected runs remain archived and do not establish
an error in the material response at an accepted strain. [Equilibrium](../results/structural_benchmarks/equilibrium_checks.csv)
[Newton history](../results/structural_benchmarks/global_newton_history.csv)
[Rejected refinement steps](../results/structural_benchmarks/refinement.log)

Native 3-, 5- and 9-point wrapper runs use the configured Simpson counts.
The pinned factory accepts positive counts, with five as its default. The
implemented alternating 4/2 interior weights give the conventional composite
Simpson rule for odd counts of at least three. Those are the counts qualified
here. At the B01 peak the 3-, 5- and 9-point independent moments are
1806.83, 2681.96 and 2511.28 N mm. The dense 257-point reference is
2533.52 N mm on the same load path. B01's dense section comparisons distinguish thickness quadrature
from in-plane discretization and local discrete BE error. B02 retains its
independently equilibrated discrete section at each count. The load subdivision
study compares accepted histories at the same commands and retains rejected
steps. Stock finite-step stresses and flow differ from P/C and each law
uses the corresponding native tangent. [Thickness refinement](../results/structural_benchmarks/thickness_refinement.csv)
[Increment refinement](../results/structural_benchmarks/load_increment_refinement.csv)

After two warm-ups per law, four complete runs per case and law were measured
in alternating order, with one OpenMP thread and fixed CPU affinity. M01S
used 12 MITC4 cells and 64 accepted steps. B02 used 24 cells and 128 steps.
The measured time includes step setup/prediction, native nonlinear solve and
step finalization. Initialization, direct Skyline time and output time are
recorded separately. Individual constitutive, element and global assembly
timings are unavailable with this instrumentation.

| Case | P median | C median | S median | C/P | S/P |
|---|---:|---:|---:|---:|---:|
| M01S | 0.107 s | 0.155 s | 0.246 s | 1.45 | 2.29 |
| B02 | 0.390 s | 0.451 s | 0.560 s | 1.16 | 1.44 |

These are fixed-discretization measurements. The accuracy-cost table uses the
projected solution with 128 subdivisions per segment on the identical mesh
and compares separate force, displacement and bending moment errors. Some
coarse M01S runs did not complete and therefore have no final cost-accuracy
point. On B02 at 32 subdivisions the final moment error relative to P128
was 0.206 N mm for P and C and 0.244 N mm for S, at median costs of
0.386, 0.457 and 0.569 s. On M01S at 32 subdivisions, S was closer to P128
in axial force, while P and C were closer in transverse displacement.
Because the reference is an accepted discrete history, the cost
comparison does not imply a continuous-time accuracy level.
[Raw timings](../results/structural_benchmarks/structural_timing_raw.csv)
[Medians and IQRs](../results/structural_benchmarks/structural_timing_summary.csv)
[Accuracy versus cost](../results/structural_benchmarks/accuracy_vs_cost.csv)

## Corotational, energy and output checks

CRB applies a pure end moment to a 160 × 10 × 2 mm cylindrical strip with
free axial and transverse translations and free bending rotations away from
the root. The standard static scheme updates the nodal orientations. Elastic,
P, C and S completed at both 8 and 16 subdivisions per segment in both
families. The independent section solves for κ at each total moment and
evaluates the circular-arc position. The projected tip reached about
0.254 rad at 1.2My and retained about 0.0340 rad after unloading. Only the
smallest moment stage is used for the small-rotation check. Committed
quaternions matched the single-axis nodal rotation values within 3.34e-15
in sign-independent quaternion distance. The repeated
06a.1 compatible rigid motions and preloaded covariance were retained.
The old zero-rotation prescribed displacements remain incompatible-kinematics
diagnostics. [Corotational data](../results/structural_benchmarks/corotational_comparison.csv)
[Rigid motion regression](../results/structural_benchmarks/baseline_06a1/examples/)

External work is accumulated by trapezoidal integration of applied forces and
reaction work against accepted increments. Material internal work is integrated
using stress and strain at the accepted section points. The recoverable in-plane
energy uses the elastic compliance, and plastic dissipation comes from the
committed state. At the end of B01 the projected values are 209.336 N mm
external work, 104.758 N mm recoverable energy and 104.695 N mm dissipation.
The 0.116 N mm mismatch between trapezoidal material work and their sum
quantifies finite-step integration. P01 has a 0.960 N mm difference between
external work and section membrane-bending work at the final state. The latter
omits the shear and drilling terms. These diagnostics apply to the quasi-static
tests. [Energy diagnostics](../results/structural_benchmarks/energy_diagnostics.csv)

Primary layer checks read committed assembly states. The public MITC4
surface-Mises extraction remains a separate postprocess. The final baseline
projected P01 sample differed by 0.00593 MPa from the corresponding committed
top-layer stress evaluation. For that B01 sample the difference was at
roundoff. The dedicated 06a.1 reproduction establishes the separate
synthetic-deformation-gradient path. Stock structural outputs were compared
at the same loads. Its committed layer and dissipation fields were not
extracted for this task. [Plate output comparison](../results/structural_benchmarks/plate_comparison.csv)
[Previous output-path investigation](modern_shell_integration_findings.md#15-task-06a1-verification-coverage-closure)

## External reference limits and next gates

The documented SSNL501 case is a uniformly loaded fixed-fixed beam tested
at collapse, with different formulations, restraints and response quantities.
SSNP303 is a stack of three plane-stress continuum elements with different
perfect-plastic material parameters. Neither case matches these shell load
paths and constraints. No external solver was run. The analytical and
independent section and plate controls above are the qualification basis.
[Code_Aster SSNL501](https://demo-docaster.simvia-app.fr/versions/v17/manuals/man_v/v6/v6.02.501/index.html)
[Code_Aster SSNP303](https://docaster-en-codeaster-doc-4113bb35b8213385c636b94f1536856d7f617.gitlab.io/manuals/man_v/v6/v6.03.303/index.html)

For the separately authorized contact track, retain the free-DOF pre-contact
states as reaction and work controls and compare assembly-consistent
resultants after adding contact. For the five-component extension, retain
B02 and P01 as three-component regression controls and independently verify
the coupled shear tangent before using it in a structural equilibrium
comparison. The two tracks remain distinct in revision 7.
[Work plan](../WORK_PLAN.md)
[Reproduction and package verification](../results/structural_benchmarks/REPRODUCE.md)
