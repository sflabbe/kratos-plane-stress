"""Build and exercise an instrumented copy of the experiment, outside the upstream patch."""

import argparse
import os
from pathlib import Path
import shutil

from scripts.task07bc1b.build import FILES, MITC

FAULT = "TASK07BC1B_FAULT"


def prepare(source, target):
    for path in FILES:
        destination = target / path
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source/path, destination)
    source_file = target/MITC
    data = source_file.read_text()
    substitutions = {
        "#include <cmath>": "#include <cmath>\n#include <cstdlib>",
        "    int corrections = 0;": """    int corrections = 0;
    const char* p_fault = std::getenv("TASK07BC1B_FAULT");
    const std::string fault = trial.Step == 2 && p_fault ? p_fault : "";""",
        "                CalculateMaterialResponse(parameters, i, true, true, rProcessInfo);": """                KRATOS_ERROR_IF(fault == "candidate_section" && evaluations == 2 && i == 2)
                    << "verification failure inside candidate section evaluation";
                CalculateMaterialResponse(parameters, i, true, true, rProcessInfo);""",
        "        residual_norm = norm_2(ra);": """        if (fault == "iteration_exhaustion" || fault == "globalization_exhaustion") {
            ra.clear();
            ra[0] = fault == "iteration_exhaustion" ? 1.0 / evaluations : 1.0;
        }
        residual_norm = norm_2(ra);
        if (fault == "enhanced_solve") {
            h(0, 0) = std::numeric_limits<double>::quiet_NaN();
        }""",
        "        const Vector rhs = -ra;": """        KRATOS_ERROR_IF(fault == "interior_iteration" && corrections == 1)
            << context(system) << ": verification failure at interior correction";
        const Vector rhs = -ra;""",
    }
    for old, new in substitutions.items():
        if data.count(old) != 1:
            raise RuntimeError(f"Fault build insertion point changed: {old}")
        data = data.replace(old, new)
    source_file.write_text(data)


def exercise(out):
    from scripts.task07bb import native as N
    from scripts.task07bc1.campaign import Evidence
    from scripts.task07bc1.fixtures import targets
    from scripts.task07bc1b.campaign import fingerprint
    from scripts.task07bc1b.solver import GuardedFixture
    from scripts.taskc02.fail_fast import UnacceptedStep
    import numpy as np

    ev = Evidence()
    out.mkdir(parents=True, exist_ok=True)
    fixture = ("fault_injection", "square", "P06", (), 0., 0., 20, 1)
    checks = {
        "interior_iteration": "corrections 1",
        "candidate_section": "verification failure inside candidate section evaluation",
        "enhanced_solve": "nonfinite enhanced block",
        "iteration_exhaustion": "local Newton correction limit reached",
        "globalization_exhaustion": "local globalization exhausted",
    }

    class FaultFixture(GuardedFixture):
        def SolveSolutionStep(self):
            os.environ[FAULT] = self.fault
            try:
                return super().SolveSolutionStep()
            finally:
                del os.environ[FAULT]

    try:
        for fault, expected in checks.items():
            native = FaultFixture(ev, fixture, observe=False)
            native.fault = fault
            assert len(native.steps) == 2
            try:
                native.RunSolutionLoop()
            except UnacceptedStep as error:
                reason = str(error)
                assert expected in reason and native.step == 2, reason
                assert native.finalized == native.outputs == 1
                assert native.native.trial() is None
                if fault == "iteration_exhaustion":
                    assert "corrections 32" in reason
            else:
                raise AssertionError(f"Fault {fault} reached accepted-step finalization")
            replay = GuardedFixture(Evidence(), fixture, observe=False)
            replay.steps = replay.steps[:1]
            replay.RunSolutionLoop()
            assert fingerprint(native.native) == native.before_history
            for actual, expected_history in zip(native.native.layer_output(),
                                                replay.native.layer_output(), strict=True):
                np.testing.assert_array_equal(actual, expected_history)
            for variable in (N.SECTION_STRAIN, N.SECTION_RESULTANT, N.LAYER_ALPHA,
                             N.LAYER_DISSIPATION, N.LAYER_THICKNESS):
                np.testing.assert_array_equal(native.native.section_output(variable),
                                              replay.native.section_output(variable))
            np.testing.assert_array_equal(native.native.state()["A1"], replay.native.state()["A1"])
            replay.steps.append(targets(replay.ops, "P06")[1])
            replay.RunSolutionLoop()
            assert replay.finalized == 2 and fingerprint(replay.native) != native.before_history
            ev.add("local_failure_injection_checks", point=fault, status="PASS", reason=reason,
                   prior_accepted_steps=1, rejected_output_count=0, reconstructed_probe="ACCEPTED",
                   committed_sha256=native.before_history)
            print(f"{fault}: rejected before finalization, independently reconstructed probe accepted", flush=True)
    finally:
        ev.flush(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--prepare-from", type=Path)
    args = parser.parse_args()
    if args.prepare_from:
        prepare(args.prepare_from, args.out)
    else:
        exercise(args.out)


if __name__ == "__main__":
    main()
