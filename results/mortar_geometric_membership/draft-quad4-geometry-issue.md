# Draft upstream issue: `Quadrilateral3D4` inverse/membership semantics (G03 seed, not submitted)

**Observed on pinned v10.4.3 (`96bad120`), Release, GCC 13.3.0.** Standalone
reproducer: `quad-inverse-reproducer.log` (built from
`tests/mortar_segmentation/reproduce_quad_inverse.cpp` against stock
`libKratosCore`).

## Reproducer result (captured convex QUAD4, exterior query point)

```
center Jacobian condition number 1.206863086142151
corner Jacobian determinants 0.468... 0.710... 0.270... 0.513... (all positive)
quadratic discriminant -0.035498136362410587        <- no real bilinear inverse
Quadrilateral3D4::IsInside -> true (1)
returned natural coordinates (0.557721, -0.406189)
physical reconstruction error 0.79475131225313145
```

The point lies outside the convex quadrilateral and the quadratic inverse has
a negative discriminant, yet `IsInside` returns true.

## Underlying behavior in `Quadrilateral3D4` / `Geometry`

1. `PointLocalCoordinatesImplementation` starts Newton iterations at the
   reference-element center, uses a `1e-8` dimensionless step threshold, does
   not report unsuccessful convergence, and returns the final iterate after
   iteration exhaustion.
2. It divides by the normal-equation determinant without a preceding
   singularity check.
3. `IsInside()` accepts a point solely through reference-domain bounds of the
   returned natural coordinates, so an exhausted iterate outside [-1,1]^2 is
   admitted.
4. The upstream `Quadrilateral3D4IsInside` test is commented out; its recorded
   observation is that projected-point membership is not what `IsInside` tests.
5. Separate inconsistency in generic `Geometry::IsInside()`:
   `IsInsideLocalSpace()` documents -1 as failure, but the base implementation
   rejects only a return value of zero.

## Requested clarification (maintainer input needed)

The intended API semantics for (a) physical surface membership, (b) projected
membership, and (c) unsuccessful inverse mappings need clarification before
any generic change. No impact on other geometry types is claimed without
identifying actual affected implementations.

## Scope note

The G01d mortar patch does not modify `Quadrilateral3D4`, generic `Geometry`,
or their production inverse algorithms. This issue is the deferred G03 track;
the standalone reproducer was completed within G01d scope using existing test
infrastructure, without new build infrastructure.
