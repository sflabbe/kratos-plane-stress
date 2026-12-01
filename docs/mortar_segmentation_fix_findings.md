# G01b · Exact mortar segmentation correction

The local Kratos branch `bugfix/exact-mortar-segmentation` carries a three-file patch against v10.4.3, `96bad120e292818e24589cb5edc5a1237c89c550`. It fixes the numerical duplicates and false collinear intersections identified in G01a. Working in relative coordinates restores cyclic invariance at translations through `1e6`. The original `normal_partial_overlap` deck completes with 50 mm² of reference overlap and a 10 N contact resultant. [Upstream Git patch](../results/mortar_segmentation_fixed/0001-exact-mortar-segmentation.patch) · [G01a causal diagnosis](mortar_segmentation_root_cause.md)

## Candidate filtering and numerical scale

| Check | Production criterion | Rationale |
|---|---|---|
| Duplicate projected point | Distance ≤ `8 f ε L`, where `L` is the longest projected edge across both faces | Projection, rotation, edge subtraction and interpolation contribute roundoff on the local length scale. The insertion order retains the accepted vertex and its node or directed edge code. Both inside-point insertion paths use the same criterion as clipping. |
| Parallel projected edges | `abs(det(u,v)) <= 8 f ε norm(u) norm(v)` | Normalizing the determinant by the two edge lengths yields the sine of the angle between the edges. The threshold accounts for roundoff in the rotated edge directions and the cross product and has dimensions of area. Endpoints inside the opposite face continue to supply the vertices of a collinear overlap. |
| Segment endpoint slack | Original `1e-15`, approximately `4.5 ε`, on each dimensionless segment parameter | This preserves the existing acceptance of computed endpoints slightly outside `[0,1]`. The setting is independent of the zero-tolerance factor. |
| QUAD4 inverse round trip | Reconstructed point within `sqrt(ε) Lq` of the proposed inside point, with `Lq` the longest projected edge of that quad | The pinned inverse solver uses a `1e-8` dimensionless step threshold and can exhaust its iterations with an inside-looking iterate. The physical residual check uses the corresponding order of solver accuracy. It validates only an existing positive inside decision. |

Here `ε` is double precision machine epsilon and `f` is the existing zero-tolerance factor. The multiple of eight is a small allowance for the sequence of ordinary floating-point operations on a projected interface. It does not depend on the overlap area, angle ordering, or absolute coordinates. At very small angles the line-line calculation itself can be ill-conditioned. The analytical crossing test uses a slope of `2^-31`, safely above the angular roundoff criterion. Its dimensional determinant is below the stock cutoff at scale `1e-3`. Both specializations preserve the crossing and return three positive-area cells at each tested scale. The default factor 1 and factor 4 pass the controls, including the strip of width `1e-6` and both mixed geometry directions.

The G01a isolated duplicate correction recovered the original G01 area of 14.0625 mm² and preserved master node code 5. The isolated determinant correction recovered the original G02 area of 6.25 mm² and G03 area of 98.5 mm². G03 still contained a degenerate cell until duplicate rejection was also applied. The production tolerances alone pass the archived matrix. The offset sweep shows why the production patch also conditions the coordinates. [G01a independent controls](../results/mortar_segmentation_root_cause/comparison.csv) · [Tolerance-only diagnostic diff](../results/mortar_segmentation_fixed/tolerances-only.diff)

## Coordinate conditioning

The segmentation path subtracts one slave vertex before computing the slave center, projecting either face, or rotating. The same relative origin is used for forward and inverse rotation and for recovering slave-local coordinates. The utility continues to call `MortarUtilities::RotatePoint` with its existing frame convention and to use the original angular fan. `RotatePoint` is also consumed by the oriented bounding box and the native mortar rotation test. The change is confined to the inputs passed by exact segmentation.

The offset probe follows the bottom edge pair on G03 with both cyclic shifts zero. In the represented horizontal geometry, the edges have a zero determinant. Projection can change only the normal coordinate. For a common `(1e4,1e4,1e4)` offset, the rotation without its final center addition gives a determinant of `1.42e-14 mm²`. Adding the global center makes it `1.29e-11 mm²`, above the `1.78e-13 mm²` local determinant bound, and gives segment parameters near `1` and `0.0149`. The tolerance-only implementation therefore admits a false intersection and returns approximately 98.5083 mm². Adding the relative center keeps the determinant at `2.13e-14 mm²`, inside the bound. The arithmetic on already rounded absolute coordinates explains the false intersection. [Offset stage probe](../results/mortar_segmentation_fixed/offset_probe.json)

At G03's `1e6` offset, the represented overlap is approximately 98.4999999997672 mm². The difference of `2.33e-10 mm²` from the ideal 98.5 mm² is present in the input doubles. For the entire `1e6` G03 set, reconstructing the returned local cells with relative nodal coordinates gives errors of order `1e-14 mm²` against the represented area. The existing final global map used for direct cell measurements and quadrature is responsible for the remaining order-`1e-9 mm²` errors. No coordinate-magnitude correction is needed in the candidate filters. [Paired reference and area measurements](../results/mortar_segmentation_fixed/comparison.csv)

## Curved QUAD4 qualification

The centered candidate exposed an independent failure of the quadrilateral inverse on contact condition pair 1520 / 565. The projected slave face is convex. An outside master vertex returned apparent local coordinates `(0.558, -0.406)`, which caused `IsInside` to admit it. A later inverse of the same point stopped with a step of about `(1079, -877)`. With the false vertex at the fan anchor, every cell failed the existing centroid check and the overlap dropped from 1.966193019919349 to zero.

The inverse round-trip check is confined to inside-vertex insertion for projected QUAD4 faces in this utility. It rejects the false candidate and recovers 1.966193019919339. The validation cases for double-curvature integration, dynamic search and mortar mapping each pass the targeted rerun. The double-curvature test's error reporter itself raised an `AttributeError` on the unguarded candidate after the area mismatch. [Captured pair](../results/mortar_segmentation_fixed/curved_quad_pair.json) · [Before-guard trace](../results/mortar_segmentation_fixed/curved_quad_trace.log) · [Targeted test log](../results/mortar_segmentation_fixed/contact-quad-with-inverse-check.log)

The Heron-formula contribution is separate. A near-parallel test shape with the fan anchor on the nearly straight boundary exposed a genuine skinny triangle with cross-product area `1.164e-10`. Its three side lengths rounded to 1, 0.5 and 0.5, so Heron's formula returned zero. The analytical crossing regression places the fan anchor off that boundary and checks the crossing with positive weights. The separate skinny-cell Jacobian case remains pending. [Heron probe](../results/mortar_segmentation_fixed/offset_probe.json)

## Regression sweeps

The 408 archived configurations produce **2,448 measurement rows per implementation**. The extension adds a 714-configuration translation matrix and 34 analytical controls, producing **4,488 measurement rows per implementation**. Each configuration runs both `TBelong` values at orders 1, 2 and 4. The zero-offset translation entries also occur in the archived sweep.

| Sweep | Configurations | Rows per implementation | Stock failed configurations | Tolerances only | Patched |
|---|---:|---:|---:|---:|---:|
| Archived | 408 | 2,448 | 206 | 0 | 0 |
| Translations and analytical controls | 748 | 4,488 | 333 | 137 | 0 |

A configuration fails if a measurement fails any acceptance check. In the archived stock sweep, the original absolute area check alone fails in 65 configurations and 390 rows. The stricter counts above also cover direct/quadrature agreement, intersection flags, expected quadrature point counts, finite positive weights, nondegenerate cells and whether belonging codes resolve to the recorded node or two directed intersecting edges.

| Common offset | G01–G03 configurations | Stock failed | Tolerances only failed | Patched failed |
|---:|---:|---:|---:|---:|
| 0 | 34 | 22 | 0 | 0 |
| 100 | 136 | 65 | 4 | 0 |
| 1,000 | 136 | 62 | 38 | 0 |
| 10,000 | 136 | 63 | 41 | 0 |
| 100,000 | 136 | 57 | 29 | 0 |
| 1,000,000 | 136 | 53 | 21 | 0 |
| Analytical controls | 34 | 11 | 4 | 0 |

Each nonzero offset runs along X, Y and Z individually and along all three axes together. All cyclic permutations preserve the face winding. The archived absolute bound remains `1e-8 mm²`. For the additional scaling controls the comparator clips the exact binary input coordinates using rational arithmetic. It bounds evaluation and final mapping error by `64 ε L² + 8 ulp(Xmax) L`. The `ulp` term is used only in verification of the global map. The original-scale translation matrix also requires agreement with the ideal area within `1e-8 mm²`. The thin-strip bound uses the shorter integration height for mapping error and accounts for side-length conditioning. Each positive-area row has an independent area from relative nodal mapping.

At offset `1e4`, the pinned stock Linux build fails at least one check for 14, 14, 16 and 9 of the 16 G03 cyclic pairs on X, Y, Z and XYZ, respectively. All four directions pass on the patch. The independent Windows stock-wheel order-2 check at the positive combined `1e4` offset recorded nine G03 cyclic pairs outside the area bound, with several additional failures when inspecting other axes or individual weights. The count of 16 from the previous wheel investigation is specific to its experiment. [Windows wheel offset results](../results/mortar_segmentation_fixed/windows_wheel_offsets.json) · [Full comparison](../results/mortar_segmentation_fixed/comparison.csv) · [Sweep log](../results/mortar_segmentation_fixed/sweep.log)

The G03 scale controls retain two cells each. The order-2 weight totals below include the last-stage rounding in the global map.

| Scale | Ideal area (mm?) | Patched, offset 0 | Patched, XYZ offset 10,000 |
|---:|---:|---:|---:|
| 0.001 | 0.0000985 | 0.0000985000000000 | 0.0000985000000420 |
| 1 | 98.5 | 98.5000000000000 | 98.4999999999856 |
| 1,000 | 98,500,000 | 98,499,999.99999996 | 98,500,000 |

The thin strip returns two positive-area cells. The untranslated area is `1.00000000003e-8 mm?`. With a combined `1e4` translation the represented reference is `1.00000033856e-8 mm?` and the weight total is `9.99999429153e-9 mm?`. Both mixed TRI3/QUAD4 directions recover the analytical area `0.46875 ? scale?`.

## Patched Release Core

The incremental Ninja build recompiled `exact_mortar_segmentation_utility.cpp` and `simple_mortar_mapper_process.cpp`, then rebuilt or relinked the dependent Python, stock contact and staged shell-contact targets. GCC 13.3.0 and `KRATOS_BUILD_TESTING=OFF` were retained. All 22 upstream Python exact-integration tests passed after the patch. The stock run failed all four original draft cases and six added subtests. The 56 standalone upstream C++ tests cover three Core mapper tests, four contact integration tests and 49 derivative tests. They pass on both builds. [Build log](../results/mortar_segmentation_fixed/build.log) · [Upstream before](../results/mortar_segmentation_fixed/upstream-before.log) · [Upstream after](../results/mortar_segmentation_fixed/upstream-after.log) · [Native mortar tests](../results/mortar_segmentation_fixed/native-mortar-after.log)

All five unmodified canonical shell-contact examples completed and passed the existing reaction and equilibrium checks. All nine native constitutive tests and four canonical constitutive launchers passed.

| Original partial-overlap pair | Stock quadrature area (mm²) | Patched quadrature area (mm²) | Positive finite order-4 weights |
|---|---:|---:|---:|
| 3 / 1 | 31.25 | 31.25 | 18 |
| 3 / 2 | 6.25 | 6.25 | 6 |
| 4 / 1 | 6.25 | 6.25 | 6 |
| 4 / 2 | 3.125 | 6.25 | 6 |
| Total | 46.875 | 50 | 36 |

The original partial-overlap case converged in one iteration at each of four steps. At the final step the slave contact force was +10 N and the master and slave Z reactions were +10 and −10 N. The equal and opposite reactions meet the unchanged `1e-5 N` equilibrium tolerance. The existing NaN displacement norm on the fully prescribed system also appears in the G01a counterfactual. The reported displacement ratio was zero. The stock case had a separate initialization exception on zero weights, before any convergence check. [Canonical before](../results/mortar_segmentation_fixed/canonical-before.log) · [Canonical after](../results/mortar_segmentation_fixed/canonical-after.log) · [Pair and step observations](../results/mortar_segmentation_fixed/canonical-after.json)

## Stock contact regressions

The upstream contact nightly suite passes all 85 tests with each Core. Each completed grouped validation run executes 207 tests and reports five reference failures and two errors on both builds. The 36 unique validation-only cases were also run in separate processes. The stock and patched runs both pass 29, and the same seven fail on both builds. The two self-contact cases report an uninitialized mapping destination point list. The other five fail their pinned reference assertions. An initial grouped stock validation run also stopped with a segmentation fault during the nonmatching pure-slip case. That case passes when isolated on both builds. The logs preserve the grouped and isolated results. [Nightly before](../results/mortar_segmentation_fixed/contact-before-nightly.log) ? [Nightly after](../results/mortar_segmentation_fixed/contact-after-nightly.log) ? [Validation before](../results/mortar_segmentation_fixed/contact-before-validation-isolated.log) ? [Validation after](../results/mortar_segmentation_fixed/contact-after-validation-isolated.log)

The standalone mapper and curved-integration Python classes pass 12 cases on stock and 11 on the patch. The remaining `test_mortar_mapping_quad_tri` compares the displacement at node 744 to a stored stock result. Stock and the tolerance-only variant pass that assertion. The centered variant and the final patch give the same changed displacement.

The affected slave condition 1363 pairs with master elements 2117 and 2123. Stock admits the same outside master corner in both pairs, then rejects the cells whose fan centroids fall outside the slave. The centered path excludes that corner. Independent clipping of the projected polygons gives areas of 0.188281 and 0.512724. The mapped cell areas are 0.046913 and 0.152938 on stock, and 0.188406 and 0.513218 on the patch. The small projected-to-mapped differences come from evaluating the cells on the original curved slave geometry. This explains the reference mismatch at the pair level. Qualification of the stored nodal displacement reference is pending. [Standalone before](../results/mortar_segmentation_fixed/standalone-python-mortar-before.log) ? [Standalone after](../results/mortar_segmentation_fixed/standalone-python-mortar-after.log) ? [Mixed-mapper variant checks](../results/mortar_segmentation_fixed/mixed-mapper-isolation.log) ? [Pair trace](../results/mortar_segmentation_fixed/mixed_mapper_pair_trace.log)

The C01a stock-shell suite retains six ordinary passes. Its four stock segmentation expected failures become unexpected successes with the patch, so the existing unittest CLI exits 1 on that result. The original C01a expectations remain archived. [C01a before](../results/mortar_segmentation_fixed/stock-shell-before.log) ? [C01a after](../results/mortar_segmentation_fixed/stock-shell-after.log) ? [Machine-readable metadata](../results/mortar_segmentation_fixed/metadata.json)

## Reproduction on the pinned Debian staging build

Run from the Windows workspace mounted into Debian. The existing Release installation must be stock when recording the `stock` phase. Build and comparison outputs can use a separate results directory.

```bash
ws=/mnt/c/Users/sflab/kratos-plane-stress
root="$HOME/task03a-kratos-v10.4.3"
src="$root/Kratos"
staging="$root/kratos-plane-stress"
work="$root/g01b-reproduction"
out="$work/results"
patch="$ws/results/mortar_segmentation_fixed/0001-exact-mortar-segmentation.patch"
runner="$ws/tests/mortar_segmentation/run_fixed.sh"
mkdir -p "$out"
git -C "$src" switch bugfix/exact-mortar-segmentation
git -C "$src" apply --include=kratos/tests/test_exact_integration.py "$patch"
bash "$runner" stock "$src" "$staging" "$work" "$out"
bash "$runner" two "$src" "$staging" "$work" "$out"

git -C "$src" apply --exclude=kratos/tests/test_exact_integration.py "$patch"
git -C "$src" diff --check
grep '^KRATOS_BUILD_TESTING:BOOL=OFF$' "$staging/.build/build/CMakeCache.txt"
cmake --build "$staging/.build/build" --parallel 6
cmake --install "$staging/.build/build"
bash "$runner" patched "$src" "$staging" "$work" "$out"

cd "$ws"
python3 -m tests.mortar_segmentation.compare_fixed \
    "$work" "$out/comparison.csv" "$out/sweep-summary.json" stock two patched
python3 -m tests.mortar_segmentation.offset_probe "$work/stock-extended.csv" "$out/offset_probe.json"
```

The `stock` and `patched` grouped validation commands can return nonzero because the pinned validation suite contains baseline failures. Continue with the subsequent commands and compare the isolated exit statuses.

```bash
cd "$staging"
source scripts/env.sh
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
libs="$staging/.build/install/libs"
gtest="$root/g01-tests/googletest-03597a01ee50ed33e9dfd640b249b4be3799d395"
bash "$ws/tests/mortar_segmentation/build_native_regressions.sh" \
    "$src" "$libs" "$gtest" "$work/native-tests"
LD_LIBRARY_PATH="$work/stock:$libs" "$work/native-tests/mortar-native-tests" --gtest_brief=1
LD_LIBRARY_PATH="$libs" "$work/native-tests/mortar-native-tests" --gtest_brief=1

for phase in before after; do
    contact="$work/contact-$phase-validation"
    phase_libs="$libs"
    if [[ "$phase" == before ]]; then phase_libs="$work/stock:$libs"; fi
    (
        cd "$contact"
        PYTHONPATH="$contact:$src/kratos/tests:$ws:$PYTHONPATH" LD_LIBRARY_PATH="$phase_libs" \
            python3 -X faulthandler -u "$ws/tests/mortar_segmentation/run_contact_validation.py" \
            "$work/validation-$phase-logs" "$out/contact-$phase-validation-isolated.json"
        PYTHONPATH="$contact:$src/kratos/tests:$ws:$PYTHONPATH" LD_LIBRARY_PATH="$phase_libs" \
            python3 -X faulthandler -u -m unittest -v test_mortar_mapper.TestMortarMapperCore \
            test_double_curvature_integration.TestDoubleCurvatureIntegration
    )
    (
        cd "$ws"
        LD_LIBRARY_PATH="$phase_libs" python3 -X faulthandler -u -m unittest -v tests.test_stock_shell_contact
        LD_LIBRARY_PATH="$phase_libs" python3 -m tests.mortar_segmentation.curved_quad_probe \
            "$ws/results/mortar_segmentation_fixed/curved_quad_pair.json"
        LD_LIBRARY_PATH="$phase_libs" python3 -m tests.mortar_segmentation.curved_quad_probe \
            "$ws/results/mortar_segmentation_fixed/mixed_mapper_pairs.json"
    )
done
```

To repeat the supplemental Windows wheel check from the Windows workspace, copy the stock raw translation CSV to `.build/g01b/stock-extended.csv` and run the already installed stock environment.

```powershell
.venv-stock/Scripts/python.exe -m tests.mortar_segmentation.offset_probe `
    .build/g01b/stock-extended.csv results/mortar_segmentation_fixed/windows_wheel_offsets.json --wheel
```
