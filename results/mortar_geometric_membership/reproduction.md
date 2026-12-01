# G01d reproduction commands

All commands run from the Windows workspace mounted into Debian WSL2
(`/mnt/c/Users/sflab/kratos-plane-stress`), with the pinned build root
`root=$HOME/task03a-kratos-v10.4.3` (here `/home/sebastian/task03a-kratos-v10.4.3`),
`staging="$root/kratos-plane-stress"`, stock snapshot `"$root/g01b/stock"`,
and work area `"$root/g01d"` holding the `B2` (stock+B2), `AB2` (A+B2),
`reference` (stock+proposed reference) and `master` (`b4e99e6f`) worktrees plus
the interposition libraries `B2.so` / `AB2.so`.

Set `MSYS_NO_PATHCONV=1` when invoking `wsl -d Debian -- ...` with `/mnt/c/...`
paths from Git Bash.

## 1. Geometric regression matrix (five configurations)

```bash
cd "$ws"   # /mnt/c/Users/sflab/kratos-plane-stress
bash .build/g01d-run.sh            # runs tests/mortar_segmentation/run_membership_qualification.sh
                                   # for modes stock A B2 AB AB2 into results/mortar_geometric_membership/framework
bash .build/g01d-compare.sh        # raw CSVs -> geometric_comparison.csv / geometric_summary.json
                                   # and rotation_translation_comparison.csv / rotation_translation_summary.json
```

Each mode runs the 408 archived + 748 extended configurations and the 102
rotation-and-translation configurations (both TBelong specializations, orders
1/2/4), the captured curved QUAD4 pair, the 56 native mortar tests, the 24 Core
exact-integration tests, the focused QUAD4 upstream checks, the 8 mapper tests
(AB/AB2 with the proposed reference), the 85 nightly contact tests, the grouped
validation suite, the canonical shell-contact run and both staging modes.
Per-command exit statuses are recorded in `framework/process_status.csv`.

## 2. Focused membership matrix, benchmarks, standalone reproducer

```bash
bash tests/mortar_segmentation/build_membership_probes.sh "$root" "$root/g01d"
LD_LIBRARY_PATH="$root/g01b/stock:$staging/.build/install/libs" \
    "$root/g01d/reproduce-quad-inverse" > results/mortar_geometric_membership/quad-inverse-reproducer.log
# per mode m in stock B2 AB AB2, with the LD_LIBRARY_PATH/LD_PRELOAD selection used in .build/g01d/run_probes.sh:
"$root/g01d/membership-$m" --require-direct        # focused matrix (B2/AB2 only)
"$root/g01d/membership-$m" --benchmark              # performance microbenchmarks
# isolated stock run capturing the terminate diagnostic:
LD_LIBRARY_PATH="$root/g01b/stock:$staging/.build/install/libs" "$root/g01d/membership-stock"
```

## 3. Patches and upstream-master applicability

```bash
ws=/mnt/c/Users/sflab/kratos-plane-stress
out="$ws/results/mortar_geometric_membership/patches"
git -C "$root/g01d/AB2" diff 96bad120e292818e24589cb5edc5a1237c89c550 -- \
    kratos/utilities/exact_mortar_segmentation_utility.h \
    kratos/utilities/exact_mortar_segmentation_utility.cpp \
    kratos/tests/test_exact_integration.py > "$out/0001-exact-mortar-geometric-membership.patch"
git -C "$root/g01d/master" apply --check "$out/0001-exact-mortar-geometric-membership.patch"
git -C "$root/g01d/master" apply --check "$out/0002-mapper-reference-node-744.diff"
# recorded in patches/master-applicability.log; master is b4e99e6f17599fe48ce0da10ae29be21477cab11
```

Applicability on master was checked with `git apply --check` only; master has
not been built or numerically tested.
