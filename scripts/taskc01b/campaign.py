"""Run C01b in isolated working directories and retain the actual process logs."""
import argparse
import csv
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

from tests.test_contact_canonical_inputs import EXPECTED, GALLERY

ROOT = Path(__file__).resolve().parents[2]
GALLERY_MODERN = GALLERY.parent / "modern_shell_validation"
INPUTS = ("MainKratos.py", "ProjectParameters.json", "StructuralMaterials.json", "Mesh.mdpa")
PYTHON = (sys.executable, "-X", "faulthandler", "-u")


def json_file(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")


def csv_file(path, rows):
    if not rows:
        raise ValueError(f"No records for {path.name}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class Campaign:
    def __init__(self, evidence, work):
        self.out = evidence.resolve()
        self.work = work.resolve()
        self.env = os.environ["CONTACT_ENV"]
        self.records = []
        (self.out / "logs").mkdir(parents=True, exist_ok=True)
        self.work.mkdir(parents=True, exist_ok=True)

    def run(self, name, args, cwd=ROOT, prefix=None):
        path = self.out / "logs" / f"{self.env}_{name}.log"
        cmd = shlex.join(str(a) for a in args)
        with path.open("w", encoding="utf-8") as log:
            log.write(f"$ cd {shlex.quote(str(cwd))} && {cmd}\n")
            for key in ("CONTACT_ENV", "LD_LIBRARY_PATH", "LD_PRELOAD", "PYTHONPATH",
                        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
                log.write(f"{key}={os.environ.get(key, '')}\n")
            log.flush()
            status = subprocess.run(args, cwd=cwd, stdout=log, stderr=subprocess.STDOUT).returncode
            log.write(f"Exit status: {status}\n")
        self.records.append(dict(environment=self.env, case=name, cwd=str(cwd),
                                 command=cmd, exit_status=status, log=str(path.relative_to(self.out))))
        print(f"{self.env} {name} {status}", flush=True)
        if prefix is None:
            return status
        return [json.loads(line[len(prefix):]) for line in path.read_text(
            encoding="utf-8", errors="replace").splitlines() if line.startswith(prefix)]

    def stage(self, source, tag):
        missing = [item for item in INPUTS if not (source / item).is_file()]
        if missing:
            raise FileNotFoundError(f"{source}: {missing}")
        target = self.work / self.env / tag
        shutil.copytree(source, target, dirs_exist_ok=True, ignore=shutil.ignore_patterns(
            "vtk_output", "__pycache__", "results", "*.log"))
        if not all((target / item).is_file() for item in INPUTS):
            raise RuntimeError(f"Incomplete staged deck: {target}")
        return target

    def legacy(self):
        if self.env == "G":
            self.run("legacy_inputs", [*PYTHON, "-m", "unittest", "-v",
                                      "tests.test_contact_canonical_inputs"])
            binary = self.work / "fixed_face_penalty"
            build = self.run("kernel_build", ["g++-13", "-std=c++17", "-O2", "-UNDEBUG",
                "-Iapplications/ShellContactApplication/custom_utilities",
                "applications/ShellContactApplication/tests/cpp_tests/test_fixed_face_penalty.cpp",
                "-o", binary])
            if not build:
                self.run("kernel", [binary])
            membership = Path(os.environ["C01B_AB2"]).with_name("membership-AB2")
            self.run("g01d_membership", [membership, "--require-direct"])
        self.run("legacy_native", [*PYTHON, "-m", "unittest", "-v", "tests.test_contact_canonical_native"])
        self.run("g01d_control", [*PYTHON, os.environ["C01B_G01D_TEST"],
                                  "TestExactIntegration.test_projected_quadrilateral_membership", "-v"])
        self.run("g01d_captured", [*PYTHON, "-m", "tests.mortar_segmentation.curved_quad_probe",
                                  "results/mortar_segmentation_fixed/curved_quad_pair.json"])
        rows = []
        for name, expected in EXPECTED.items():
            target = self.stage(GALLERY / name / "source", "legacy_" + name)
            self.run("legacy_launch_" + name, [*PYTHON, "MainKratos.py"], target)
            observed = self.run("legacy_observe_" + name, [*PYTHON, "-m", "tests.observe_contact_baseline"],
                                target, "BASELINE_OBSERVATION ")
            raw = {row["id"]: row for row in observed if row["phase"] == "raw_pair"}
            committed_slip = 0.
            for step in (row for row in observed if row["phase"] == "step"):
                time = round(step["time"], 8)
                if name == "friction_cycle":
                    if time <= 1:
                        x, z = 0., -.1*time
                    elif time <= 2:
                        x, z = .01*(time-1), -.1
                    elif time <= 3:
                        x, z = .01+.19*(time-2), -.1
                    elif time <= 4:
                        x, z = .2, -.1+.2*(time-3)
                    elif time <= 5:
                        x, z = .2+.1*(time-4), .1
                    else:
                        x, z = .3, .1-.2*(time-5)
                    pressure = 2*max(0., -z)
                    cap = .3*pressure
                    traction = max(-cap, min(cap, x-committed_slip))
                    committed_slip = x-traction
                    normal, tangent = 100*pressure, abs(100*traction)
                else:
                    gap0 = .05 if name == "normal_full_overlap" else 0.
                    normal = 20*time if name == "normal_free_dofs" else 2*max(0., .1*time-gap0)*expected
                    tangent = 0.
                area = sum(p["reference_overlap_mm2"] for p in step["pairs"])
                forces = [sum(p["slave_contact_force_N"][i] for p in step["pairs"]) for i in range(3)]
                rows.append(dict(environment=self.env, case=name, time=time,
                    status="observed", area_mm2=area, expected_area_mm2=expected,
                    raw_cell_areas_mm2=[v["cell_area_mm2"] for v in raw.values()],
                    raw_pair_areas_mm2=[v["weight_sum_mm2"] for v in raw.values()],
                    pair_samples=[len(v["samples_xy_weight"]) for v in raw.values()],
                    slave_normal_N=forces[2], expected_normal_N=normal, slave_tangent_x_N=forces[0],
                    expected_tangent_magnitude_N=tangent, reactions_N=step["reaction_N"],
                    reaction_moments_Nmm=step["reaction_moment_Nmm"],
                    free_z_mm=step["free_z_displacements_mm"], free_dofs=step["free_dof_count"],
                    native_solve_flag=step["converged"], iterations=step["iterations"],
                    physical_pass=abs(area-expected) <= 1e-8 and abs(forces[2]-normal) <= 1e-5
                    and abs(abs(forces[0])-tangent) <= 1e-5))
            if not observed:
                rows.append(dict(environment=self.env, case=name, status="execution_failed",
                                 expected_area_mm2=expected,
                                 raw_cell_areas_mm2=[v["cell_area_mm2"] for v in raw.values()],
                                 raw_pair_areas_mm2=[v["weight_sum_mm2"] for v in raw.values()],
                                 pair_samples=[len(v["samples_xy_weight"]) for v in raw.values()],
                                 reason=self.records[-1]["log"]))
            elif raw and not any(row["phase"] == "step" for row in observed):
                rows.append(dict(environment=self.env, case=name, status="initialization_failed",
                    expected_area_mm2=expected, raw_cell_areas_mm2=[v["cell_area_mm2"] for v in raw.values()],
                    raw_pair_areas_mm2=[v["weight_sum_mm2"] for v in raw.values()],
                    pair_samples=[len(v["samples_xy_weight"]) for v in raw.values()],
                    reason=self.records[-1]["log"]))
        json_file(self.work / f"{self.env}_legacy.json", rows)

    def focused(self):
        if self.env != "G":
            raise ValueError("The focused G01d replay requires environment G")
        membership = Path(os.environ["C01B_AB2"]).with_name("membership-AB2")
        for i in range(1, 7):
            self.run(f"g01d_membership_replay_{i}", [membership, "--require-direct"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("legacy", "build", "modern", "focused"))
    parser.add_argument("evidence", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    campaign = Campaign(args.evidence, args.work)
    if args.phase == "modern":
        from scripts.taskc01b.modern import run_modern
        run_modern(campaign)
    elif args.phase == "legacy":
        campaign.legacy()
    elif args.phase == "focused":
        campaign.focused()
    else:
        if campaign.run("observer_build", ["bash", "scripts/taskc01b/build_native.sh",
                                           campaign.work / "observer"]):
            raise SystemExit("Observer build failed")
    json_file(campaign.out / f"{campaign.env}_{args.phase}_executions.json", campaign.records)


if __name__ == "__main__":
    main()
