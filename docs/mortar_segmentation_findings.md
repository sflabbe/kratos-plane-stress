# Task 03a · Native exact mortar segmentation

The diagnostic calls both overloads of
`ExactMortarIntegrationUtility<3,N,TBelong>::GetExactIntegration` from the
pinned `KratosCore` library. One overload returns triangular cells in
slave-local coordinates. The other returns slave-local integration points with
physical weights. The diagnostic maps each cell back to the slave plane and
computes its area from half the norm of the cross product of its edges.

The default triangulation is exercised for both `TBelong` values. The test
crosses every winding-preserving start node of each face with exchange,
identity, translation by (3, −7, 11) mm, a common three-dimensional rotation,
separations of 0 and 0.05 mm, and integration orders 1, 2 and 4. The distance
threshold is `1e24` mm, as in the C01a fixtures. The 0.05 mm separation puts
the original slave plane below the master plane before the coordinate
transform. Both normals are transformed with the coordinates.

The analytical targets are 14.0625, 6.25 and 98.5 mm² for G01, G02 and G03,
respectively. The independent Python polygon intersection from the C01a
suite checks those targets on the input coordinates projected to their common
plane. Its clipping function requires counterclockwise input, so it receives
counterclockwise copies. The C++ utility receives the supplied order and
normal on each face.

The CSV stores slave and master coordinates and normals in the order sent
to Kratos. The shift indices refer to the original faces before an exchange.
Frame values 0, 1 and 2 mean identity, translation and rotation. Each cell
contains its vertices followed by its physical area. A vertex contains the
local coordinate, the global coordinate and, for `TBelong=true`, the raw
upstream belonging enum value. Each quadrature record contains the local
coordinate, the global coordinate and the physical weight. The JSON arrays
inside the CSV use strings for non-finite floating point values.

## Reproduction

Start from the [clean native installation](native_baseline_findings.md#reproduction).

```bash
source scripts/env.sh
export OMP_NUM_THREADS=1
cmake --build .build/build --target mortar_segmentation --parallel 2
.build/build/applications/ShellContactApplication/mortar_segmentation .build/mortar-raw.csv
mkdir -p results/mortar_segmentation
python3 -m tests.mortar_segmentation.compare \
  .build/mortar-raw.csv results/mortar_segmentation/comparison.csv
```

The executable returns 1 when a row fails an intersection flag or either area
comparison against the analytical target at the absolute tolerance of
`1e-8 mm²`. It writes all rows before returning. The export independently
verifies the analytical targets and adds signed errors from polygon
intersection. A failed geometry stays in the archive with its full target.

## Measured from the clean Linux Release build

The original coincident fixtures at order 2 gave the following results in
both template specializations. Both overloads reported an intersection in
every row of the sweep, including the zero-weight G01 results.

| Fixture | Polygon area (mm²) | Sum of cell areas (mm²) | Quadrature weight sum (mm²) | Returned cell areas (mm²) |
|---|---:|---:|---:|---|
| G01 · TRI3 | 14.0625 | 9.99e-15 | 0 | 6.66e-15, 3.33e-15 |
| G02 · TRI3 | 6.25 | 3.125 | 3.125 | 3.125, 4.44e-15 |
| G03 · QUAD4 | 98.5 | 65.1666666667 | 65.1666666667 | 0, 15.9166666667, 0, 49.25 |

G01 returned two nearly collinear cells around a duplicated vertex at
(10, 10) mm. In G02 one of the two returned cells has near-zero area.
G03 returned a collinear cell and a cell with a repeated vertex. The
original ordering reproduces the area loss with orders 1, 2 and 4.

The sweep ran 2,448 rows with 390 failures. Both specializations produced
identical intersection flags, cell counts, area totals and quadrature for
each input. The counts in this table are **per specialization**.

| Fixture | Rows | Failures | Identity failures | Translated failures | Rotated failures | Non-finite weight sums |
|---|---:|---:|---:|---:|---:|---:|
| G01 | 324 | 42 | 36 | 0 | 6 | 0 |
| G02 | 324 | 27 | 18 | 0 | 9 | 0 |
| G03 | 576 | 126 | 66 | 42 | 18 | 54 |

Advancing only the original slave start node by one or exchanging the
original master and slave recovered the analytical totals at order 2 for
each coincident fixture. Advancing only the original master start node by
one retained all three original failures. The full sweep still contains
failures with exchanged faces, separated planes and transformed coordinates.
Failure counts are the same at each integration order. The largest
absolute area error among accepted rows is `1.57e-13 mm²`.

The G03 cell-area totals span 50 to 132.5833333333 mm². For each
specialization, 39 G03 rows gave the correct direct cell area and still
failed the quadrature test. Across both specializations, 108 G03 rows
returned non-finite weight totals. Some accepted area rows still contained
individual zero weights. The acceptance status covers the two area
comparisons and intersection flags.

These are geometry-level failures in the default segmentation path.
In the staged contact baseline, the final TRI3 pair of
`normal_partial_overlap` has the G02 ordering and supplies six zero
order-4 weights to the contact condition. This stops initialization before
equilibrium assembly. The geometry diagnosis is independent of the contact
law or tangent.

[Raw comparison CSV](../results/mortar_segmentation/comparison.csv) ·
[Matrix and build metadata](../results/mortar_segmentation/metadata.json) ·
[Staged contact findings](native_baseline_findings.md#staged-shell-contact)
