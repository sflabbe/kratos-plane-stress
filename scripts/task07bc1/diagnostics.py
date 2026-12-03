"""Reproduce the two residual derivatives and the near-singular native EAS solve."""

import argparse
from pathlib import Path

import numpy as np

from scripts.task07bb import native as N
from scripts.task07bc1.campaign import Evidence
from scripts.task07bc1.fixtures import nodes, targets
from scripts.task07bc1.native_element import NativeElement
from scripts.task07bc1.operators import Operators, nodal_target
from scripts.task07bc1.reference import FD_FLOOR, Reference, norm, relative


def unbalanced(ev, geom, case):
    xy = nodes(geom)
    ops = Operators(xy)
    _, u = targets(ops, case)
    alpha = np.zeros(5)
    ref = Reference(ops)
    base = ref.assemble(u, alpha, True)

    def native_force(target):
        trial = NativeElement(xy, 0.)
        trial.begin()
        trial.set_target(target)
        K, rhs = trial.system()
        if norm(trial.state()["A0"]) != 0:
            raise RuntimeError("Fixed-alpha control changed native alpha")
        return K, -rhs

    d = np.sin(np.arange(24)+1)
    d /= norm(d)
    native_K, native_r = native_force(u)
    native_newton = (native_K @ (d/ops.scale))/ops.scale
    expected = (base.schur() @ (d/ops.scale))/ops.scale

    def correction(blocks):
        return np.linalg.solve(blocks.haa.T, blocks.kua.T).T

    for step in (2e-7, 6e-8, 2e-8):
        scale = step*ops.length
        step_u = scale*d/ops.scale
        p, m = ref.assemble(u+step_u, alpha, True), ref.assemble(u-step_u, alpha, True)
        if p.branches != base.branches or m.branches != base.branches:
            ev.add("unequilibrated_newton_checks", geometry=geom, case=case, step=step,
                   status="BRANCH_TRANSITION")
            continue
        derivative = (p.condensed_force()-m.condensed_force())/(2*scale)/ops.scale
        derivative_native = (native_force(u+step_u)[1]-native_force(u-step_u)[1])/(2*scale)/ops.scale
        nonconstant = -((correction(p)-correction(m))@base.ra)/(2*scale)/ops.scale
        ev.add("unequilibrated_newton_checks", geometry=geom, case=case, step=step,
               status="SMOOTH", enhanced_residual=norm(base.ra),
               native_rhs_error=norm((native_r-base.condensed_force())/ops.scale),
               native_schur_error=relative(native_newton, expected, FD_FLOOR),
               derivative_versus_schur_error=relative(derivative, expected, FD_FLOOR),
               native_residual_fd_error=relative(derivative_native, derivative, FD_FLOOR),
               derivative_correction_norm=norm(nonconstant),
               corrected_residual_fd_error=relative(expected+nonconstant, derivative, FD_FLOOR))


def near_singular(ev):
    xy = nodes("square")
    ops = Operators(xy)
    ref = Reference(ops)
    ey_singular = (0.5-N.NU)*N.FY/(N.E*np.sqrt(.75))
    for offset in (1e-4, 1e-6, 1e-8, 0.):
        u = nodal_target(ops, ex=.003, ey=ey_singular+offset)
        b = ref.assemble(u, np.zeros(5), True)
        native = NativeElement(xy, 0.)
        native.begin()
        native.set_target(u)
        try:
            K, rhs = native.system()
        except RuntimeError as err:
            ev.add("enhanced_near_singular_native", offset=offset,
                   status="NATIVE_SOLVE_EXCEPTION", reason=str(err))
            continue
        cache = native.state()
        finite = bool(np.isfinite(cache["Hinv"]).all() and np.isfinite(K).all() and np.isfinite(rhs).all())
        entry = dict(offset=offset, reference_rank=int(np.linalg.matrix_rank(
            b.haa, tol=1e-10*norm(b.haa))), finite=finite)
        if finite:
            entry.update(native_inverse_norm=norm(cache["Hinv"]),
                         native_inverse_residual=norm(b.haa@cache["Hinv"]-np.eye(5)),
                         native_schur_norm=norm(K/np.outer(ops.scale, ops.scale)),
                         native_condensed_force_norm=norm(rhs/ops.scale),
                         native_enhanced_residual=norm(cache["res"]),
                         predicted_fixed_u_alpha_correction=norm(cache["Hinv"]@cache["res"]))
        ev.add("enhanced_near_singular_native", **entry, status="DIAGNOSTIC")
    print("Native LU behavior recorded across four approaches to rank loss", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    ev = Evidence()
    try:
        for geom, case in (("square", "E02"), ("square", "P03"), ("distorted", "P05")):
            unbalanced(ev, geom, case)
        near_singular(ev)
    finally:
        ev.flush(args.out)


if __name__ == "__main__":
    main()
