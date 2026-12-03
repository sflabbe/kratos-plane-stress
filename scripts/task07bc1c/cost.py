"""Time matched initialized element paths without committed history changes."""

import argparse
from pathlib import Path
from statistics import median
from time import perf_counter_ns

from scripts.task07bc1.campaign import Evidence
from scripts.task07bc1.fixtures import nodes, targets
from scripts.task07bc1.native_element import trace
from scripts.task07bc1.operators import Operators
from scripts.task07bc1b.native import LocalElement
from scripts.task07bc1c.campaign import element


def time_call(call, count):
    start = perf_counter_ns()
    for _ in range(count):
        call()
    return (perf_counter_ns()-start)/count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--archived-b", action="store_true")
    args = parser.parse_args()
    ev = Evidence()
    for geometry, fixture in (("square", "E01"), ("square", "P05"), ("square", "P06"), ("distorted", "P05")):
        xy = nodes(geometry)
        prefix, u = targets(Operators(xy), fixture)
        factors = (0.,) if args.archived_b else (0., .1)
        models = [element(xy, factor, prefix) for factor in factors]
        for native in models:
            native.set_target(u)
            for _ in range(10):
                native.system()
        timed = {factor: {k: [] for k in ("combined", "rhs", "lhs", "initialization")} for factor in factors}
        for repeat in range(5):
            for i in range(len(factors)) if repeat % 2 == 0 else reversed(range(len(factors))):
                native, factor = models[i], factors[i]
                for kind, call in (("combined", native.system), ("rhs", native.rhs), ("lhs", native.lhs)):
                    timed[factor][kind].append(time_call(call, 200))
                cold = [LocalElement(xy, factor, initialize=False) for _ in range(32)]
                start = perf_counter_ns()
                for instance in cold:
                    trace.initialize(instance.element, instance.info)
                timed[factor]["initialization"].append((perf_counter_ns()-start)/len(cold))
        for native, factor in zip(models, factors, strict=True):
            status = native.trial()["status"]
            for kind, times in timed[factor].items():
                med = median(times)
                zero = median(timed[0.][kind])
                ev.add("computational_cost_checks", case=f"{geometry}/{fixture}",
                       configuration="B" if args.archived_b else "C", factor=factor, path=kind,
                       calls_per_repeat=32 if kind == "initialization" else 200, times_ns_per_call=times,
                       median_ns_per_call=med, incremental_vs_c_zero_ns=med-zero if not args.archived_b else None,
                       local_corrections=int(status[4]), section_evaluations=int(status[5]),
                       globalization_evaluations=int(status[6]-1), extra_stored_reference_doubles=0 if args.archived_b else 101)
        if len(models) == 2:
            assert (models[0].trial()["status"][4:7] == models[1].trial()["status"][4:7]).all()
    ev.flush(args.out)
    print("Completed matched 200-call timing repeats; RHS and LHS deltas include the native API and assembly")


if __name__ == "__main__":
    main()
