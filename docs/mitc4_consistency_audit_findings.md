# Task 07b-C1.1-A · MITC4 consistency audit

**Recommendation.** After owner review, implement a narrowly scoped 07b-C1.1-B experiment on the existing linear `MITCThickShellElement3D4N`. Solve enhanced equilibrium at the actual nodal target using fixed committed section histories. Require both the nodal and enhanced tests to pass before global accepted-step finalization. Retain the pinned baseline. 07b-C1.1-B through E await separate authorization. Structural qualification 07b-C2 remains blocked. [Implementation sequence](../results/mitc4_consistency_audit/implementation_sequence.md)

| Gate | Result | Main evidence |
|---|---|---|
| A1 · Pinned baseline | PASS | R01–R04 reproduced on Release with matching loaded library fingerprints |
| A2 · Public Kratos | PASS WITH DOCUMENTED LIMITATIONS | Three exact revisions compared. Later revisions inspected in source |
| A3 · OpenSees | PASS WITH DOCUMENTED LIMITATIONS | ASDShellQ4 source and solver lifecycle traced. Native peer unavailable locally |
| A4 · Independent experiments | PASS | Controlled update comparisons, drilling derivative and work, nullspace/range compatibility and S03 trajectory |
| A5 · Correction design | PASS WITH DOCUMENTED LIMITATIONS | Fixed-target solve and rejection specified. Drilling envelope and S03 cause open |
| A6 · Implementation recommendation | PASS | B–E function map and portable evidence |

## Pinned baseline and regressions

| Reproducer | Fresh result |
|---|---|
| R01 · S01 elastic and plain | Native acceptance after one iteration. Free nodal residual `1.7053025658242404×10⁻¹³ N`, enhanced residual `27.222608946789514 N/mm`, maximum committed strain gap `7.11872881910809×10⁻⁵` |
| R01 · S01 legacy | Native global residual `4.263256414560601×10⁻¹⁴ N` and cached enhanced residual `27.222608946789485 N/mm`. The new-section strain diagnostic is unavailable for the legacy wrapper |
| R02 · D04 | At the central step `6×10⁻⁸`, complete tangent error `1.4517099238789709%`, normal-rotation row discrepancy `116.41207479780946%`, missing scaled tangent `7544.5484554021095 N/mm`. Independent omitted-term calculation leaves a relative remainder `1.12×10⁻¹⁰` |
| R03 · H rank loss | Rank four at offset `10⁻⁸` and the singular limit under the archived numerical threshold. At the limit `σ_min=1.697723443309468×10⁻¹³`, reference residual `1.2391332327135674×10⁻¹⁴ N/mm` and native inverse defect `0.43584480312522744` |
| R04 · Distorted S03 | Single-step and subdivided each rejected their first trial, with zero finalizations. Last reconstructable scaled strains were roughly 861 and 2228 before the constitutive assertion. Both targets have a regular, independently equilibrated reference |

All 204 comparisons agreed with archived full-precision values and inputs under the recorded tolerances. The extra replays passed the 07a material tangent and 07b-B section tangent controls, all six atomic failure injections, and the 26 P05 smooth directions with worst native relative error `7.10×10⁻¹¹`. S05 rejected with zero finalizations. The original C02-C material guard accepted seven increments, rejected step eight and left finalization and output false for that step. This isolated regression used its archived contact configuration. [Baseline and regression tables](../results/mitc4_consistency_audit/baseline_reproduction.csv) · [Native metadata](../results/mitc4_consistency_audit/metadata.json) · [C02-C fresh trace](../results/mitc4_consistency_audit/native/C02_C/material_projected_guarded.json)

## Public sources

| Solver | Reference | Exact revision |
|---|---|---|
| Kratos | v10.4.3 | `96bad120e292818e24589cb5edc5a1237c89c550` |
| Kratos | v10.4.4, latest release at retrieval | `4f78f8a4a9dc3d92d5e1405ed3e7d10d05ec5b32` |
| Kratos | public master | `8bf80e7600d5ecfd625fa0b58722907a9de439da` |
| OpenSees | public master | `72bb3211fbb8acbae2dd7725c2bfcfbc9bf7bb42` |

Newer Kratos revisions retain the five-mode callback update, trial-stiffness drilling coefficient with its derivative omitted, and unchecked enhanced inversion. v10.4.4 adapts matrix storage for the backend and makes the optional Eigen shear-row assignment explicit. Master adds local-axis and stress output. The strategy and fixed/RHS assembly sequence still admit the source mechanisms. Nothing in that comparison establishes numerical behavior on the later binaries. The modern shell migration discussions support the choice of development target and give independent historical context. [Kratos compatibility matrix](../results/mitc4_consistency_audit/kratos_reproducer_matrix.csv) · [Issue and commit history](../results/mitc4_consistency_audit/upstream_issue_history.md)

OpenSees uses four geometry-dependent AGQ6-I enhancements, mean subtraction, MITC4 transverse shear and optional quaternion corotation. Its `update()` consumes one cached Newton correction before setting trial section deformation. Its linear tangent request can zero the enhanced residual cache. The commit path commits the last section trial, and standard convergence sees the condensed system only. The default drilling coefficient comes from the initial section shear stiffness. It multiplies a blended Hughes–Brezzi row. `-drillingNL` adds a committed damage multiplier. `-noeas` is a formulation option set at construction. The enhanced inversion returns LAPACK status at the matrix layer and the element discards it. These findings support reference-elastic drilling and explicit cache ownership as transferable ideas. The peer does not supply a local acceptance or rank-rejection design. Its section conventions and repository/file rights differ, and the evidence package contains independent equations rather than peer source files. [OpenSees comparisons](../results/mitc4_consistency_audit/peer_solver_comparability.csv) · [Source and license register](../results/mitc4_consistency_audit/external_source_and_license_register.md)

## Correction evidence and open questions

Across 13 scenarios with independently integrated constrained-3D layer response, the assembly-reference update removes the elastic double count. In nonlinear cases one correction can still leave `23.38 N/mm` in mixed membrane–shear, `55.27 N/mm` in partial membrane plasticity and `52.41 N/mm` in the nonproportional case. The fixed-target local solve reached the C1 residual limit. The seven source-schedule controls distinguish the peer's post-update cache from the linear tangent-only overwrite and show why a stale cache can matter after a rejected trial. The controls use the same physical C1 operators and histories. [EAS replicas](../results/mitc4_consistency_audit/eas_update_replica_checks.csv) · [Peer cache schedule](../results/mitc4_consistency_audit/opensees_cache_schedule_checks.csv)

The reference-elastic constant recovers the stock virgin coefficient. Its derivative stayed below `6.0×10⁻¹⁰` across all 24 smooth columns on 12 regular/distorted and historical fixtures. It preserves compatible physical modes. At factor 0.1 and with normal rotations fixed, the square extensively plastic P06 incremental membrane-shear stiffness increased by `10.55%`. The imposed rotation diagnostic also shows substantial artificial work at low physical loads. Treat C1 as the first drilling candidate and qualify a boundary-condition and work envelope before selecting its use. [Candidate comparison](../results/mitc4_consistency_audit/drilling_candidate_comparison.csv) · [Work checks](../results/mitc4_consistency_audit/drilling_energy_checks.csv)

The singular fixture isolates an alternating pure membrane x mode aligned with the perfect-plastic null of all 68 layers. Its small enhanced residual and compatibility with the coupling provide a range-space witness at that point. A bounded full-rank solve with elastic scaling, factorization status, condition and per-RHS backward-error checks should reject the archived deficient states before accepted finalization. In S03 the scaled enhanced condition is modest before the large corrections and drilling is disabled. Late section rank loss follows excursions outside the qualified strain range. The observed trajectory supports multiple interacting mechanisms and leaves the initiating cause unresolved. [Enhanced solve policy](../results/mitc4_consistency_audit/enhanced_solve_policy.md) · [S03 failure analysis](../results/mitc4_consistency_audit/distorted_failure_analysis.md)

## Reproducibility and boundaries

The run reused pinned production libraries. The initial local observer was stale and lacked required bindings. The replay rebuilt only the observer in scratch and preserved the failed logs. A preliminary verification script also used the sampled transverse-shear scalar where it needed the complete virgin section tangent for drilling. The experiment now integrates the full elastic matrix and asserts equality with the virgin native coefficient before each geometry's comparison. Reported C1 values come from the corrected replay. The project production files and the loaded libraries were fingerprinted before and after. The pinned checkout still carries its archived owner mortar modifications. The audit did not stage, commit or publish any files. The existing ignored local roadmap was updated for owner review. [Reproduction commands](../results/mitc4_consistency_audit/REPRODUCE.md) · [Failed execution logs](../results/mitc4_consistency_audit/logs/initial_attempt/) · [Portable manifest](../results/mitc4_consistency_audit/portable_manifest.json)
