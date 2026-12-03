"""Fixed-history element integration, enhanced Newton solve and drilling map."""

from dataclasses import dataclass
import hashlib

import numpy as np

from scripts.task07bb import native as N

RELATIVE = 1e-6
EQUILIBRIUM = 5e-13
STEPS = (2e-6, 6e-7, 2e-7, 6e-8, 2e-8)
FD_FLOOR = 1e-3 * N.E * N.THICKNESS
RANK = 1e-10
DRILL_FACTOR = 0.1


def norm(values):
    return float(np.linalg.norm(values))


def relative(actual, expected, floor):
    return norm(actual - expected) / max(norm(expected), floor)


def enhanced_scale(ops):
    return max(1., N.FY * N.THICKNESS * norm(ops.weights) * norm(ops.G))


def force_scale(ops):
    return N.FY * N.THICKNESS * ops.length


@dataclass
class Blocks:
    strain: np.ndarray
    stress: np.ndarray
    tangent: np.ndarray
    ru: np.ndarray
    ra: np.ndarray
    kuu: np.ndarray
    kua: np.ndarray
    kau: np.ndarray
    haa: np.ndarray
    branches: tuple | None

    def schur(self):
        return self.kuu - self.kua @ np.linalg.solve(self.haa, self.kau)

    def condensed_force(self):
        return self.ru - self.kua @ np.linalg.solve(self.haa, self.ra)


class Reference:
    def __init__(self, ops, route="wrapper"):
        self.ops = ops
        self.route = route
        self.sections = [N.NativeSection() if route == "wrapper" else
                         N.IndependentSection(route=route) for _ in ops.weights]
        self.committed_alpha = np.zeros((len(ops.weights), N.POINTS))

    def responses(self, strains, branches):
        for i, (section, strain) in enumerate(zip(self.sections, strains, strict=True)):
            if self.route == "wrapper":
                stress, matrix = section.response(strain)
                alpha = np.asarray(section.trial_value(N.LAYER_ALPHA, strain)) if branches else None
            else:
                data = section.trial(strain)
                stress, matrix = data["resultant"], data["tangent"]
                alpha = np.array([s["alpha"] for s in data["states"]]) if branches else None
            yield stress, matrix, None if alpha is None else "".join(
                "P" if flag else "E" for flag in alpha - self.committed_alpha[i] > 1e-14)

    def assemble(self, u, alpha, branches=False):
        ops = self.ops
        strain = ops.strain(u, alpha)
        stress, tangent, flags = zip(*self.responses(strain, branches), strict=True)
        s, c = np.asarray(stress), np.asarray(tangent)
        B, G, W = ops.B, ops.G, ops.weights

        def residual(a):
            return np.einsum("j,jia,ji->a", W, a, s)

        def block(a, b):
            return np.einsum("j,jia,jik,jkb->ab", W, a, c, b, optimize=True)

        return Blocks(strain, s, c, residual(B), residual(G), block(B, B), block(B, G),
                      block(G, B), block(G, G), flags if branches else None)

    def solve(self, u, initial=None, branches=True):
        alpha = np.zeros(5) if initial is None else initial.copy()
        history = []
        block = self.assemble(u, alpha)
        target = EQUILIBRIUM * enhanced_scale(self.ops)
        for _ in range(32):
            residual = norm(block.ra)
            history.append((alpha.copy(), residual))
            if residual <= target:
                if branches:
                    block = self.assemble(u, alpha, branches=True)
                return alpha, block, history
            correction = np.linalg.solve(block.haa, -block.ra)
            for cut in range(17):
                trial = alpha + correction * 0.5**cut
                updated = self.assemble(u, trial)
                if norm(updated.ra) < residual:
                    alpha, block = trial, updated
                    break
            else:
                raise EquilibriumError("No backtracking trial reduced enhanced residual", history)
        raise EquilibriumError("Enhanced Newton iteration limit", history)

    def commit_strains(self, strains):
        for i, (section, strain) in enumerate(zip(self.sections, strains, strict=True)):
            state = section.commit(strain)
            self.committed_alpha[i] = ([s["alpha"] for s in state["states"]]
                                       if self.route == "constrained" else section.committed()["alpha"])

    def history_fingerprint(self):
        digest = hashlib.sha256()
        for section in self.sections:
            for name, value in section.committed().items():
                digest.update(name.encode("ascii"))
                digest.update(np.asarray(value, dtype="<f8").tobytes())
        return digest.hexdigest()


class EquilibriumError(RuntimeError):
    def __init__(self, message, history):
        super().__init__(message)
        self.history = history


def coefficient(ops, C, factor=DRILL_FACTOR):
    """Area-weighted per-point linear combination of membrane tangent entries."""
    return 0.2 * factor * ops.weights * (C[:, 0, 0] - 2*C[:, 0, 1] + C[:, 1, 1] + C[:, 2, 2])


def drilling(ops, u, k):
    D = ops.drill
    return D.T @ (k * (D @ u)), D.T @ (k[:, None] * D)
