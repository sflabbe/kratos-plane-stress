# Proposed upstream PR description (draft, not submitted)

**Title:** Exact mortar segmentation: direct geometric membership for projected QUAD4 faces

**Summary.** Replace the inverse round-trip guard for projected quadrilateral
membership with a direct geometric predicate, and keep the relative-coordinate
conditioning and scale-aware clipping tolerances. Projected QUAD4 membership
classification no longer calls the iterative bilinear inverse at all.

**Changes** (single production patch, `patches/0001-exact-mortar-geometric-membership.patch`):

- `ExactMortarIntegrationUtility::CheckInside` now classifies projected QUAD4
  vertices with consistent edge-orientation determinants
  (`abs(det(e, p-v)) <= 8 * f * eps * |e| * |p-v|`, reusing the existing
  zero-tolerance factor). Convex quads use the four edge tests; simple concave
  quads use the two oriented triangles sharing the interior diagonal. The
  predicate supports both windings, cyclic permutations, and boundary points,
  and is invariant under the projection frame.
- Degenerate, self-intersecting or collapsed projected quads (zero winding)
  are rejected explicitly with no integration cells; this is documented, not
  silently restricted.
- TRI3 membership behavior is unchanged.
- Relative-coordinate conditioning and scale-aware clipping from the earlier
  candidate are retained; the two corrections are numerically coupled (the
  combined patch passes all sweeps, the membership predicate alone does not
  survive large offsets at small scales).
- Regression test `test_projected_quadrilateral_membership` reproduces the
  captured curved QUAD4 pair 1520/565.

A separate test-data-only diff (`patches/0002-mapper-reference-node-744.diff`)
updates the two node-744 reference values in
`test_double_curvature_integration_triangle_quadrilateral.json`
(`DISPLACEMENT_X` 45.8240702894335, `DISPLACEMENT_Y` 40.0215856216279), as
independently qualified in the G01c review; it must be reviewed separately
from the production change.

**Evidence** (pinned v10.4.3 `96bad120`, Release, GCC 13.3.0, Debian WSL2):

- 408 archived + 748 extended + 102 rotation/translation configurations, both
  TBelong specializations, orders 1/2/4: 0 failures (stock: 206/333
  configurations fail).
- Captured curved QUAD4 pair 1520/565: overlap 1.966193019919339 (A-only
  candidate returned 0; stock 1.966193019919349).
- 24 Core exact-integration tests, 56 native mortar tests (incl. 49 derivative
  tests), 85 nightly contact tests, 8 upstream mapper tests (with the separate
  reference proposal), 9 native constitutive tests and 5 canonical
  shell-contact examples all pass; grouped contact validation retains its 5
  documented reference failures + 2 errors, unchanged from stock.
- Focused membership matrix (224 checks incl. reversed winding, cyclic
  permutations, near-collinear, thin, scaled/offset, concave, self-intersecting,
  degenerate): all pass with zero inverse-mapping calls.
- Membership classification drops from ~200-255 ns to ~7-19 ns per query; the
  exterior no-real-inverse case from ~17 us to ~4.5 ns. Complete segmentation of
  the curved pair from ~26 us to ~2.6 us per call. Microbenchmarks only.

**Out of scope / not claimed:** concave QUAD4 *segmentation* support (the
triangulation and integration still assume convex overlap; only membership is
classified correctly for concave polygons); the `Quadrilateral3D4` inverse
semantics issue is filed separately; no changes to generic `Geometry`,
`Quadrilateral3D4`, Delaunator or constitutive/contact code.

Patches apply cleanly (`git apply --check`) to recorded upstream master
`b4e99e6f17599fe48ce0da10ae29be21477cab11`; numerical verification used the
pinned Release build only.
