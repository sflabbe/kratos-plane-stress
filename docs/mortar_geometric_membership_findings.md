# G01d | Direct geometric membership for projected mortar quadrilaterals (B2)

**Recommendation.** Adopt B2 in place of the inverse round-trip guard B, but ship it **combined with A** as one production correction plus a separate test-data update. B2 alone is not regression-free: at geometry scale 0.001 with a 10,000 offset (and at the 2^-10/2^20 probe scale) the direct predicate on absolute coordinates misclassifies an edge query (8 focused rows; extended-sweep failures), exactly the class of failure A's relative-coordinate conditioning fixes. A and B2 are therefore numerically coupled. The combined A+B2 implementation passes every gate that A+B passed, with identical numerical results, and additionally performs membership without any inverse mapping.

| Configuration | Mechanism | Archived 408 | Extended 748 | Rot/trans 102 | Curved pair 1520/565 |
|---|---|---:|---:|---:|---:|
| stock | inverse `IsInside` | 206 configs fail | 333 configs fail | 90/6/108 rows fail | 1.9661930199193489 |
| A only | inverse `IsInside`, relative coords | 0 | 0 | 0 | **0 (false positive corrupts fan)** |
| B2 only | direct predicate | 206 configs fail (no A) | 295 configs fail | 90/6/57 rows fail | 1.9661930199193489 |
| A+B (G01c baseline) | inverse + round-trip guard | 0 | 0 | 0 | 1.966193019919339 |
| **A+B2 (candidate)** | direct predicate + relative coords | **0** | **0** | **0** | **1.9661930199193391** |

Rows per implementation: 2,448 / 4,488 / 612. Full data:
[results](../results/mortar_geometric_membership/geometric_summary.json),
[rotation/translation](../results/mortar_geometric_membership/rotation_translation_summary.json),
[comparison CSV](../results/mortar_geometric_membership/geometric_comparison.csv).

## What B2 changes

`patches/0001-exact-mortar-geometric-membership.patch` (applies cleanly to pinned
`96bad120` and, by `git apply --check`, to recorded upstream master
`b4e99e6f17599fe48ce0da10ae29be21477cab11` — applicability only, master not built):

- `CheckInside` for a 4-node projected geometry calls `IsInsideProjectedQuad`
  instead of `Geometry::IsInside`: consistent edge-orientation tests
  `abs(det(e, p-v)) <= 8 * f * eps * |e| * |p-v|` with the existing
  zero-tolerance factor `f` and machine epsilon, evaluated on relative
  coordinates. Convex quads use the four edges; simple concave quads use the
  two oriented triangles sharing the interior diagonal. Both windings, cyclic
  permutations and boundary points are handled; vertex belonging metadata is
  preserved.
- Projected quads with zero winding (degenerate, self-intersecting, collapsed,
  repeated-vertex) are rejected up front in all six `GetExactIntegration`
  specializations: no intersection, no cells. Verified by the probe's
  segmentation rows (intersection=0, cells=0) and documented as intended
  handling, not an arbitrary numerical expectation.
- TRI3 paths are untouched; all inverse mappings still used for shape-function
  evaluation, integration-point recovery and operator construction are
  unchanged.
- A's scale-aware clipping tolerances are retained and share the same
  `IsZeroDeterminant`/`RoundoffTolerance` helpers (minimum shared dependency;
  no duplicated tolerance infrastructure).
- Regression test `test_projected_quadrilateral_membership` added to
  `test_exact_integration.py` (captured pair geometry with its normals).

## Captured QUAD4 regression and failure mechanism

The pair 1520/565 failure is a membership false positive, and B2 addresses the
mechanism, not just the symptom. The standalone reproducer
(`quad-inverse-reproducer.log`) shows stock `Quadrilateral3D4::IsInside` returning
**true** for an exterior point of a convex quad (center condition number
1.2069, all corner determinants positive 0.2708–0.7106) whose quadratic inverse
has discriminant **-0.0354981** and reconstruction error **0.79475**. With B2
the focused probe classifies the same projected quad/point as exterior
(`captured-no-real-inverse ... mask 0`) with **zero** calls to the inverse
solver (counted via a `CountingQuad` override), and the pair overlap is
1.9661930199193391, matching A+B's 1.966193019919339 within 2e-15.

## Focused membership matrix

224 query rows per implementation (interior/exterior, edge/corner,
edge-extension, 1-ulp near-edge at factor 1 and factor 0, geometric scaling
2^-10/2^10 with 2^20 offsets, nearly collinear edges, thin strip 2^-31,
concave lobes/notch/diagonal/reflex corner, self-intersecting bow-tie,
collinear, repeated vertex, captured no-real-inverse case; each under reversed
winding and all four cyclic shifts), plus 16 segmentation rows for
concave/self-intersecting/collinear/repeated-vertex fixtures under both TBelong
specializations:

| Mode | correct | mismatched | rows with inverse calls |
|---|---:|---:|---:|
| stock | 112 | 16 (near-edge-factor-zero, scaled-down-offset-edge); run terminates (SIGABRT, exit 134) at nearly-collinear-corner — isolated-process log preserved | 128 of 128 completed |
| A / AB | 112 | 16 (same two cases) | 128 of 128 completed |
| B2 | 216 | 8 (scaled-down-offset-edge only) | 0 |
| **AB2** | **224** | **0** | **0** |

The stock terminate at `nearly-collinear-corner` (Kratos `UnitNormal` exception
with NaN normal from the exhausted inverse) is recorded as observed stock
baseline behavior in `stock-focused-membership-isolated.log`; it was not
debugged further per task scope.

## Framework regressions (A+B2)

| Suite | Result |
|---|---|
| 24 Core exact-integration tests (incl. new membership test) | 24/24 OK |
| 56 native mortar tests (incl. 49 derivative tests) | all pass, exit 0 |
| 8 upstream mapper tests with proposed reference | 8/8 OK |
| 85 nightly contact tests | 85/85 OK |
| Grouped contact validation (207 tests) | 5 failures + 2 errors — identical to documented stock baseline |
| 9 native constitutive tests | 9/9 OK |
| 5 canonical shell-contact examples | all pass; `normal_partial_overlap` retains 31.25/6.25/6.25/6.25 mm², total 50 mm², 10 N, reactions within 1e-5 N |
| Stock/patched staging modes | exit 1 (stock, 4 unexpected successes) / exit 0 (patched) — meaningful statuses preserved |

Logs: `results/mortar_geometric_membership/framework/` with per-command exit
statuses in `process_status.csv`.

## Mapper reference

B2 does not change the qualified result: measured node-744 update on A+B2 is
(45.82407028943353, 40.02158562162791), identical to A+B and within tolerance of
the independently qualified proposal `DISPLACEMENT_X = 45.8240702894335`,
`DISPLACEMENT_Y = 40.0215856216279`
(`patches/0002-mapper-reference-node-744.diff`, kept as a separate reviewable
test-data change; see `mapper-qualification.log`).

## Performance (measured microbenchmarks only)

Median of 3 process repetitions, ns per operation (`performance.md`):

| Case | stock | A+B | A+B2 |
|---|---:|---:|---:|
| interior membership query | 201 | 214 | 11 |
| exterior, real inverse | 247 | 251 | 7 |
| exterior, no real inverse | 16,701 | 16,757 | 4.5 |
| boundary query | 235 | 247 | 18 |
| segmentation, captured curved pair | 25,901 | 26,588 | 2,628 |

The predicate avoids the inverse entirely (0 calls). The pathological
no-real-inverse case accelerates ~3,700x; representative queries ~10–35x; a
representative complete segmentation ~10x. These are segmentation-kernel
microbenchmarks, not solver-level claims.

## Commit structure and authorship

No authorized Git identity is configured in the pinned Kratos repository (the
G01c review commits carry the synthetic `Codex <codex@openai.com>` identity,
which this task forbids reusing), and global Git configuration must not be
modified. **Patches are therefore prepared without commits**; the repository
owner handles final authorship. Recommended review structure, given the
measured coupling:

1. `patches/0001-exact-mortar-geometric-membership.patch` — combined A+B2
   production correction including the regression test.
2. `patches/0002-mapper-reference-node-744.diff` — separately reviewable
   test-data update.
3. `patches/diagnostic-B2-only-membership.patch` and
   `patches/diagnostic-A-only-clipping.patch` — retained for review and
   reproducibility only; B2-only is not a valid standalone correction.

## Remaining limitations (unresolved, out of scope)

- `Quadrilateral3D4` inverse semantics (no convergence reporting, no
  singularity check, `IsInside` admits exhausted iterates; `Geometry::IsInside`
  -1-vs-0 inconsistency; commented-out `Quadrilateral3D4IsInside` test) —
  documented in `draft-quad4-geometry-issue.md`, deferred to G03. Not modified.
- Concave QUAD4 *membership* is now classified correctly, but triangulation,
  bilinear inverse and integration still assume convex overlap; no concave
  segmentation support is claimed.
- Skinny-cell Heron instability, fully prescribed NaN displacement norm, and
  the grouped stock crash remain as previously documented; not investigated.
- Numerical verification used the pinned Release build; upstream master
  `b4e99e6f` was checked for patch applicability only, not built or run.
- Stock/AB focused-probe terminate at the nearly-collinear-corner query is
  recorded as baseline behavior.

All G01a/G01b/G01c evidence is preserved unchanged under
`results/mortar_segmentation*` and `docs/mortar_segmentation*`.
