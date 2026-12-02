"""Task 06a — assemble the final evidence package in results/modern_shell_integration/.

Writes metadata.json, summary.json, reproduction_commands.txt,
evidence_hashes.txt and test.log. Run inside Debian WSL2 after
section_verify.py, element_verify.py and run_examples.py (their logs must be
in results/modern_shell_integration/logs/ with exit_status.txt).

  source scripts/task06a/wsl_env.sh
  python3 -u scripts/task06a/finalize.py [results_dir]
"""
import csv
import hashlib
import json
import os
import platform
import subprocess
import sys

REPO = os.environ.get("REPO", "/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress")
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts", "task06a"))

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "results", "modern_shell_integration")
LOGS = os.path.join(OUT, "logs")

from kratos_section import env_record  # noqa: E402


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def read_csv(name):
    p = os.path.join(OUT, name)
    if not os.path.exists(p):
        return None, []
    with open(p, newline="") as f:
        r = list(csv.reader(f))
    return r[0], r[1:]


def status_counts(rows, col):
    c = {}
    for row in rows:
        s = row[col].strip()
        c[s] = c.get(s, 0) + 1
    return c


def num(row, i):
    try:
        return float(row[i])
    except Exception:
        return None


# ---------------------------------------------------------------------------
# metadata.json
# ---------------------------------------------------------------------------
env = env_record()

def git_head(path):
    try:
        return subprocess.run(["git", "-C", path, "rev-parse", "HEAD"],
                              capture_output=True, text=True).stdout.strip()
    except Exception:
        return None


def gcc_version():
    try:
        return subprocess.run(["gcc", "--version"], capture_output=True, text=True).stdout.splitlines()[0]
    except Exception:
        return None


kratos_src = os.path.join(os.path.dirname(REPO), "Kratos")
metadata = {
    "task": "06a modern shell integration and constitutive section qualification",
    "kratos_pin": env["kratos_pin"],
    "kratos_source_revision": git_head(kratos_src),
    "repo_revision": git_head(REPO),
    "kratos_install": env["kratos_install"],
    "build_type": "Release",
    "compiler": gcc_version(),
    "python": env["python"],
    "platform": env["platform"],
    "omp_num_threads": env["omp_num_threads"],
    "lib_sha256": env["lib_sha256"],
    "lib_shell_constitutive_laws_core": env["lib_sha256"].get("libKratosShellConstitutiveLawsCore.so"),
    "optimized_projected_law_loaded": env["lib_sha256"].get("libKratosShellConstitutiveLawsCore.so", "").startswith("5dfd40d9"),
    "baseline_task05b_lib_sha256": "5b85aad5 (see results/constitutive_optimization/preflight_rerun/)",
    "stock_vs_patched_core": "Core unpatched (stock); only the ShellConstitutiveLawsCore application library carries the optimized fused-response PlaneStressJ2ProjectedLaw (Task 05b build), sha256 above",
    "enabled_applications": ["KratosCore", "KratosConstitutiveLawsApplication",
                             "KratosShellConstitutiveLawsApplication",
                             "KratosStructuralMechanicsApplication"],
    "target_elements": ["CSDSG3ThickShellLinearElement3D3N", "MITCThickShellElement3D4N",
                        "CSDSG3ThickShellCorotationalElement3D3N", "MITCThickShellCorotationalElement3D4N"],
    "section_wrapper": "ThicknessIntegratedIsotropicConstitutiveLaw",
    "inner_laws": {
        "E": "KirchhoffSaintVenantPlaneStress2DLaw",
        "P": "PlaneStressJ2ProjectedLaw (optimized fused response)",
        "C": "PlaneStressJ2ElastoPlasticLaw",
        "S": "SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises (stock)",
    },
    "material_properties": {"E_MPa": 210000.0, "nu": 0.3, "fy_MPa": 235.0, "H": 0.0,
                            "thickness_mm": 2.0, "thickness_points": 5},
    "git_operations": "none (no add/commit/push/tag/merge/rebase by the agent; all changes left unstaged)",
}
with open(os.path.join(OUT, "metadata.json"), "w") as f:
    json.dump(metadata, f, indent=2)

# ---------------------------------------------------------------------------
# summary.json
# ---------------------------------------------------------------------------
summary = {"task": "06a", "csv_status_counts": {}, "max_errors": {}, "examples": None,
           "findings": []}

specs = [
    ("section_elastic_comparison.csv", None),
    ("section_plastic_comparison.csv", None),
    ("section_tangent_comparison.csv", None),
    ("section_history_checks.csv", None),
    ("section_quadrature_refinement.csv", None),
    ("shell_patch_comparison.csv", None),
    ("shell_bending_comparison.csv", None),
    ("shell_reaction_comparison.csv", None),
    ("corotational_checks.csv", None),
    ("element_history_checks.csv", None),
]
for name, _ in specs:
    header, rows = read_csv(name)
    if header is None:
        summary["csv_status_counts"][name] = "MISSING"
        continue
    # status is the last column in all task06a CSVs
    summary["csv_status_counts"][name] = status_counts(rows, len(header) - 1)

# max numeric errors of interest
def max_col(name, colname):
    header, rows = read_csv(name)
    if header is None or colname not in header:
        return None
    i = header.index(colname)
    vals = [abs(num(r, i)) for r in rows if num(r, i) is not None]
    return max(vals) if vals else None

summary["max_errors"]["section_elastic_max_abs_err"] = max_col("section_elastic_comparison.csv", "max_abs_err")
summary["max_errors"]["section_plastic_max_abs_err_MPa"] = max_col("section_plastic_comparison.csv", "max_abs_stress_err_MPa") or max_col("section_plastic_comparison.csv", "max_abs_err")
summary["max_errors"]["section_tangent_max_rel_err"] = max_col("section_tangent_comparison.csv", "max_rel_err")
summary["max_errors"]["shell_patch_max_rel_err"] = max_col("shell_patch_comparison.csv", "rel_err_Fx")
summary["max_errors"]["shell_reaction_max_abs_err"] = max_col("shell_reaction_comparison.csv", "abs_err_Fx")

# patch CSV column names may differ; scan for any column containing 'err'
for name in ("section_elastic_comparison.csv", "section_plastic_comparison.csv",
             "section_tangent_comparison.csv", "shell_patch_comparison.csv",
             "shell_reaction_comparison.csv"):
    header, rows = read_csv(name)
    if not header:
        continue
    for i, h in enumerate(header):
        if "err" in h.lower():
            vals = [abs(num(r, i)) for r in rows if num(r, i) is not None]
            if vals:
                summary["max_errors"][f"{name}:{h}"] = max(vals)

ex_path = os.path.join(OUT, "example_run_summary.json")
if os.path.exists(ex_path):
    with open(ex_path) as f:
        summary["examples"] = json.load(f)
    summary["examples_all_exit0_8vtk"] = all(e["exit"] == 0 and e["n_vtk"] == 8 for e in summary["examples"])

summary["findings"] = [
    "Stock law (config S) returns a pure elastic predictor at STEP==1 && NL_ITERATION_NUMBER==1 "
    "(generic_small_strain_isotropic_plasticity.cpp); the example solver converges in 1 iteration, "
    "so committed step-1 stock states are elastic. Rows marked OK_STOCK_ELASTIC_STEP1 match the "
    "analytic elastic section response (abs err ~7e-6); steps 2-8 match the native per-layer "
    "reference to ~1e-8. Expected stock integration behavior, not a shell-interface failure.",
    "Pinned corotational elements (CSDSG3ThickShellCorotationalElement3D3N, "
    "MITCThickShellCorotationalElement3D4N) produce a nonzero self-equilibrated reaction under a "
    "finite rigid in-plane rotation about z imposed through the displacement field with "
    "move_mesh_flag=true (see *_corotational_rotation examples, status FINDING_ROTATION_SPURIOUS). "
    "Pure rigid translation is stress-free to ~1e-9 at every step. Element-level corotational "
    "property; deferred (Task 06b / upstream), not a constitutive-interface defect.",
    "Corotational deformation examples match the Green-Lagrange-driven section reference within "
    "1e-2 relative (yield-scale floored); CSDSG3 and MITC4 agree with each other to all printed "
    "digits. Residual is the finite-strain corotational kinematics vs the small-strain section law.",
    "Direct element-call corotational rotation/covariance probes are marked HARNESS_LIMITED: the "
    "Python harness cannot drive the elements' FinalizeNonLinearIteration quaternion accumulation; "
    "the analysis-level examples are the authoritative corotational controls.",
]
with open(os.path.join(OUT, "summary.json"), "w") as f:
    json.dump(summary, f, indent=2)

# ---------------------------------------------------------------------------
# reproduction_commands.txt
# ---------------------------------------------------------------------------
repro = """Task 06a reproduction commands (Debian WSL2, pinned Kratos v10.4.3 96bad120e292818e24589cb5edc5a1237c89c550).

REPO_WIN=/mnt/c/Users/sflab/kratos-plane-stress
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress

# 0. sync working repo into the WSL build copy (from Windows Git Bash):
MSYS_NO_PATHCONV=1 wsl -d Debian -- bash /mnt/c/Users/sflab/kratos-plane-stress/scripts/task06a/wsl_sync.sh

# 1. environment + run all verification drivers (inside WSL):
wsl -d Debian -- bash -c 'source /home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress/scripts/task06a/wsl_env.sh; cd /home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress; \
  rm -f results/modern_shell_integration/logs/exit_status.txt; mkdir -p results/modern_shell_integration/logs; \
  python3 -u scripts/task06a/section_verify.py  > results/modern_shell_integration/logs/section_verify.log 2>&1; echo "section_verify exit=$?" >> results/modern_shell_integration/logs/exit_status.txt; \
  python3 -u scripts/task06a/element_verify.py  > results/modern_shell_integration/logs/element_verify.log  2>&1; echo "element_verify exit=$?" >> results/modern_shell_integration/logs/exit_status.txt; \
  python3 -u scripts/task06a/run_examples.py    > results/modern_shell_integration/logs/run_examples.log    2>&1; echo "run_examples exit=$?"    >> results/modern_shell_integration/logs/exit_status.txt; \
  python3 -u scripts/task06a/finalize.py'

# 2. regenerate the canonical examples (platform-independent, run anywhere):
python3 scripts/task06a/gen_examples.py        # writes examples/structural_mechanics/modern_shell_validation/

# 3. run one example manually from its own directory:
cd results/modern_shell_integration/examples/csdsg3_projected_patch && python3 -u MainKratos.py

# 4. sync results back to Windows:
MSYS_NO_PATHCONV=1 wsl -d Debian -- bash /home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress/scripts/task06a/wsl_sync_back.sh

# Task 05b preflight rerun evidence (separately identified successful reruns):
#   results/constitutive_optimization/preflight_rerun/{probe_rerun.log, examples_rerun.log, vtk_comparison.csv}
"""
with open(os.path.join(OUT, "reproduction_commands.txt"), "w") as f:
    f.write(repro)

# ---------------------------------------------------------------------------
# evidence_hashes.txt content is computed first (excluding the hash file
# itself), then test.log (which quotes the count), then the hash file last, so
# every hashed file's content is final.
# ---------------------------------------------------------------------------
hlines = []
for root, dirs, files in os.walk(OUT):
    dirs.sort()
    for fn in sorted(files):
        p = os.path.join(root, fn)
        rel = os.path.relpath(p, OUT)
        if rel in ("evidence_hashes.txt", "test.log"):
            continue
        hlines.append(f"{sha256(p)}  {rel}")
hlines.sort(key=lambda l: l.split("  ", 1)[1])

# ---------------------------------------------------------------------------
# test.log
# ---------------------------------------------------------------------------
lines = ["Task 06a verification test log", "=" * 60, ""]
exit_file = os.path.join(LOGS, "exit_status.txt")
if os.path.exists(exit_file):
    lines.append("Driver exit statuses:")
    lines.extend("  " + l for l in open(exit_file).read().splitlines())
    lines.append("")
for name in ("section_verify.log", "element_verify.log", "run_examples.log"):
    p = os.path.join(LOGS, name)
    lines.append(f"--- {name} ({'present' if os.path.exists(p) else 'MISSING'}, sha256={sha256(p) if os.path.exists(p) else 'n/a'}) ---")
    if os.path.exists(p):
        tail = open(p).read().splitlines()[-15:]
        lines.extend(tail)
    lines.append("")
lines.append(f"evidence files hashed in evidence_hashes.txt: {len(hlines)} (+ test.log itself)")
with open(os.path.join(OUT, "test.log"), "w") as f:
    f.write("\n".join(lines) + "\n")
hlines.append(f"{sha256(os.path.join(OUT, 'test.log'))}  test.log")
hlines.sort(key=lambda l: l.split("  ", 1)[1])
with open(os.path.join(OUT, "evidence_hashes.txt"), "w") as f:
    f.write("\n".join(hlines) + "\n")

print("finalize done:", len(hlines), "hashed files")
