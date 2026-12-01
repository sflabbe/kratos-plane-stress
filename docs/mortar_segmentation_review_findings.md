# G01c | Exact mortar segmentation review

**Recommendation.** Submit A and B together in one PR as two reviewable commits. A fixes the planar clipping failures and passes the geometry sweeps. On its own it fails a curved QUAD4 regression and three existing QUAD4 contact and mapper checks. B restores those checks through a local inverse round-trip validation. Keep the separately proposed two-value mapper reference change visible in review.

| Commit | Scope | Local revision |
|---|---|---|
| A | Scale-aware duplicate and determinant checks, relative coordinates, planar regressions | `0c666cfadd9b1a878b81242ba3d28e0b735f1458` |
| B | Verify a projected QUAD4 inverse before accepting a vertex, curved-pair regression | `59f798811b0a42abb1e872d15ca8fe9ec5ab53a0` |

The commits are on the local `review/exact-mortar-segmentation` branch in a separate worktree. The production files at B match the installed G01b Core source. The build remains at `96bad120e292818e24589cb5edc5a1237c89c550`, Release, GCC 13.3, `KRATOS_BUILD_TESTING=OFF`. A is measured with its own compiled segmentation translation unit interposed on the stock library. Stock and A+B use the existing installed libraries. The mapper recorder is also a diagnostic-only interposition. [Combined patch](../results/mortar_segmentation_review/exact-mortar-segmentation.patch) | [Commit A patch](../results/mortar_segmentation_review/0001-Condition-exact-mortar-clipping-in-relative-coordina.patch) | [Commit B patch](../results/mortar_segmentation_review/0002-Validate-projected-quadrilateral-inverse-mappings.patch)

## Mixed QUAD4/TRI3 mapper

The primary result is the pinned `test_mortar_mapping_quad_tri` with its default angular triangulation. It maps from TRI3 origin elements in `Parts_Parts_Auto2` to QUAD4 destination conditions in `Parts_Parts_Auto1`. The source historical displacement is the nodal coordinate vector `(X,Y,Z)`. The scalar temperature equals `Z`. The test passes no linear solver and uses explicit dual mortar at integration order 2, three quadrature points per integration triangle. After the patch, the test's historical `DISPLACEMENT_X` and `DISPLACEMENT_Y` at node 744 exceed the original absolute reference tolerance of `1e-3`. `DISPLACEMENT_Z` and scalar temperature stay within it. [Stock test log](../results/mortar_segmentation_review/stock-regressions.log) | [A+B test log](../results/mortar_segmentation_review/AB-regressions.log)

For each pair the mapper computes the slave mass matrix `G = integral(Ns Ns^T)` and the diagonal measure `E = diag(integral(Ns))`. The dual transformation is `Ae = E G^-1` when the inversion passes the condition check. It uses the identity fallback when the check fails. The mortar operators are `D = integral((Ae Ns) Ns^T)` and `M = integral((Ae Ns) Nm^T)`. It assembles `M u_source - D u_destination` and divides the accumulated update at each destination node by the assembled diagonal `Dii`, stored as `NODAL_AREA`. The Gauss point is projected onto the TRI3 plane along the interpolated slave nodal normal before evaluating master barycentric functions.

The numerical reference uses rational clipping in the slave projection plane and an independent NumPy implementation of the bilinear QUAD4 functions and inverse, TRI3 barycentric functions, normal projection, and dual operators. The order-2 reconstruction integrates the captured cell vertices as flat triangles mapped to the original slave. A second calculation integrates the rationally clipped polygon on the bilinear slave through the surface Jacobian. It uses a tensor Gauss rule mapped to each triangle and compares 8 and 12 points per axis. The flat-cell area, the curved-surface integral and the projected polygon area are different measures.

| Pair | Rational projected area | Stock flat-cell area | A+B flat-cell area | Independent curved area | Stock / A+B `Dii` at node 744 |
|---|---:|---:|---:|---:|---:|
| 1363 / 2117 | 0.188280800 | 0.046912569 | 0.188406043 | 0.188352602 | 0.010904766 / 0.121245924 |
| 1363 / 2123 | 0.512723866 | 0.152937676 | 0.513218282 | 0.512999279 | 0.034913799 / 0.174675781 |

Stock accepts a spurious outside master corner and loses overlap in both pairs when its fan centroid checks reject triangles. With one stock triangle in pair 2117, the three-point quadrature gives a rank-deficient four-node slave mass matrix and the mapper uses the identity fallback. A+B yields two valid triangles there and uses the dual basis. For 2123 the number increases from two to three. The two pairs increase the combined node-744 diagonal contribution from 0.045818566 to 0.295921705. They also change the two `M u_source` contributions. For X these are approximately 0.917897 and 1.602135 on stock, and 5.557834 and 8.016102 on A+B. The assembled diagonal across all 24 incident pairs changes from 3.266539302 to 3.516642442. [G01b pair trace](../results/mortar_segmentation_fixed/mixed_mapper_pair_trace.log) | [Independent operator results](../results/mortar_segmentation_review/mapper_qualification.json)

The independently computed order-2 D and M entries for the 24 pairs agree with the captured operators within `1.16e-12` absolute. Combining them with the penultimate iterate reproduces the sixth and final source-test update at node 744 within `5e-13` for every component on all three builds. This uses the whole incident row, including off-diagonal terms from pairs that use the identity fallback. The refinement checks hold neighboring nodal values fixed while comparing the node row. For A+B, the resulting conditional row solution is approximately `(45.82487067, 40.02266583, 3.90742268)` with refined flat-cell quadrature and `(45.82483264, 40.02277624, 3.90738160)` on the independent curved domain. Increasing the curved quadrature from 8 to 12 points per axis changes the conditional result by under `4e-12`. The stored assertion is for the pinned order-2 discretization and its stopping rule.

Partition of unity gives `D 1 = M 1` to within `4.45e-15` across the recomputed pairs. The live constant-field control at node 744 gives `(0.99999712, -1.99999424, 2.99999136)` on A+B for source `(1,-2,3)`, consistent with the mapper's iterative stopping. The TRI3 interpolation reproduces coordinate fields at their projected integration coordinates. Equality with the destination nodal coordinates is not a suitable affine reproduction check on these noncoincident curved interfaces. A separate coplanar TRI3-to-QUAD4 control reproduces a three-component affine field to within `1.78e-15` absolute on all three builds.

### Proposed reference change

| Historical component at node 744 | Existing reference | Proposed order-2 reference |
|---|---:|---:|
| `DISPLACEMENT_X` | 45.820688332486334 | 45.8240702894335 |
| `DISPLACEMENT_Y` | 40.01984855627179 | 40.0215856216279 |

The isolated proposal changes these two entries in the non-inverted fixture. With A+B and the proposal applied to a throwaway worktree, all eight upstream mapper tests pass at their existing tolerances. The verified Core, G01b fixture and two production commits retain the original golden data. The proposal is an explicit test-data review item and is required for the standalone mapper assertion to pass. [Proposed two-value update](../results/mortar_segmentation_review/proposed-node-744-reference.diff) | [Mapper suite with proposal](../results/mortar_segmentation_review/AB-proposed-reference.log)

## Rotation followed by translation

The archived rigid rotation is followed by translation along the XYZ diagonal with Euclidean magnitude 0, `1e4` or `1e6`. At each magnitude the matrix covers 34 G01-G03 cyclic configurations. Across the three magnitudes this gives **102 geometry configurations** and **612 measurement rows per implementation** with both belonging specializations and orders 1, 2 and 4.

| Translation magnitude | Rows per implementation | Stock failed rows | A failed rows | A+B failed rows | Max ideal-to-represented area shift | Max A+B segmentation error | Max A+B final-map error |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 204 | 90 | 0 | 0 | <1e-14 | 2.84e-14 | 2.84e-14 |
| 10,000 | 204 | 6 | 0 | 0 | 1.08e-12 | 2.84e-14 | 5.00e-12 |
| 1,000,000 | 204 | 108 | 0 | 0 | 5.29e-10 | 1.42e-14 | 1.39e-9 |

Areas are in mm squared. The represented reference clips the projected binary coordinates with rational arithmetic. Mapping returned cells using relative nodal coordinates isolates segmentation error against that reference. Reintroducing global coordinates accounts for the final map error. The area controls use the existing G01b mapped-area bound with no new tolerance increase. Belonging, flags, cell areas and all weights also pass on both candidates.

At the largest offset stock also returns positive but very thin cells in 18 rows. They are distinct from the exactly zero and roundoff-area cells seen in the stock rotation-only rows. The large-offset thin cells have positive cross-product area and zero quadrature weights, consistent with the separate Heron limitation. No nonfinite weight totals occur in this new sweep. No such cells or quadrature failures occur with A or A+B on these inputs. [Paired measurement CSV](../results/mortar_segmentation_review/rotation_translation_comparison.csv) | [Rotation/translation summary](../results/mortar_segmentation_review/rotation_translation_summary.json)

## Patch review and regression results

| Check | Stock | A | A+B |
|---|---|---|---|
| 408 archived configurations, 2,448 rows | 206 configurations fail at least one check | All pass | All pass |
| 748 G01b extended configurations, 4,488 rows | 333 configurations fail at least one check | All pass | All pass |
| 24 Core Python exact integration tests | 19 failed cases or subtests | Curved inverse regression fails | All pass |
| Curved QUAD4 pair 1520 / 565 | Returns 1.966193019919349 | Returns zero | Returns 1.966193019919339 |
| Existing curved integration, dynamic search and same-type quad mapper | All three pass | All three fail | All three pass |
| Mixed mapper, original reference | Pass | X/Y assertion fails | X/Y assertion fails; eight mapper tests pass with the separate proposed reference edit |
| Staging C01a | 6 passes and 4 expected failures in stock mode | | All 10 pass in patched mode |

The upstream cases cover duplicate rejection, false collinear intersections, translations across every cyclic G03 ordering, scales, thin strips, near-parallel crossings and both mixed geometry directions. The curved-pair test constructs two Core conditions and independently sums cross-product areas of the two mapped slave triangles. Its A-only failure is a false intersection flag. The B patch preserves the existing inside decision and validates its inverse residual using the already shared maximum-edge calculation. A reuses the relative-coordinate helper across the explicit geometry and belonging specializations. The clipping path retains the original angular fan, insertion precedence and directed belonging encoding. The public utility API is unchanged. The altered clipping and insertion helpers are protected implementation details. The explicit C01a modes select the assertion type before any measurement. The matching stock and patched runs exit 0. Both crossed runs exit 1. [Mode exit checks](../results/mortar_segmentation_review/c01a-mode-check.log)

The two production commits apply cleanly to the recorded upstream master revision `b4e99e6f17599fe48ce0da10ae29be21477cab11` in a detached worktree. `git diff --check` passes there. Numerical verification used the pinned libraries only. [Master revision](https://github.com/KratosMultiphysics/Kratos/commit/b4e99e6f17599fe48ce0da10ae29be21477cab11) | [G01b preserved baseline](mortar_segmentation_fix_findings.md)

Known limitations are the separate skinny-cell Heron instability and upstream-master runtime verification. The existing fully prescribed NaN displacement norm and non-reproducible grouped stock crash remain recorded in G01b. Neither was investigated here.

## Reproduction on Debian

From the Windows workspace mounted into Debian, with the original G01b installation and stock snapshot available:

```bash
ws=/mnt/c/Users/sflab/kratos-plane-stress
root="$HOME/task03a-kratos-v10.4.3"
pinned="$root/Kratos"
staging="$root/kratos-plane-stress"
stock="$root/g01b/stock"
pack="$ws/results/mortar_segmentation_review"
review="$root/g01c/review-reproduction"
git -C "$pinned" worktree add --detach "$review" 96bad120e292818e24589cb5edc5a1237c89c550
git -C "$review" am "$pack"/000[12]-*.patch
bash "$ws/tests/mortar_segmentation/run_review.sh" \
    "$review" "$staging" "$stock" "$root/g01c/reproduction" "$root/g01c/reproduction-results"
```

Record and check the upstream reference in a separate worktree.

```bash
git -C "$pinned" ls-remote https://github.com/KratosMultiphysics/Kratos.git refs/heads/master
git -C "$pinned" fetch --depth=1 https://github.com/KratosMultiphysics/Kratos.git \
    refs/heads/master:refs/remotes/upstream-review/master
git -C "$pinned" worktree add --detach "$root/g01c/master-check" b4e99e6f17599fe48ce0da10ae29be21477cab11
git -C "$root/g01c/master-check" apply --check "$pack/exact-mortar-segmentation.patch"
git -C "$root/g01c/master-check" apply "$pack/exact-mortar-segmentation.patch"
git -C "$root/g01c/master-check" diff --check
```

Reproduce the prospective test-data change in its own pinned worktree.

```bash
git -C "$pinned" worktree add --detach "$root/g01c/reference-reproduction" "$(git -C "$review" rev-parse HEAD)"
git -C "$root/g01c/reference-reproduction" apply "$pack/proposed-node-744-reference.diff"
cd "$staging"
source scripts/env.sh
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
cd "$root/g01c/reference-reproduction/kratos/tests"
python3 -m unittest -v test_mortar_mapper
```
