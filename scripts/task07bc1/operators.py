"""Reconstruct the planar linear MITC4 operators from nodal coordinates."""

import numpy as np

SIGNS = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])
GAUSS = SIGNS / np.sqrt(3)


def shape(xi, eta):
    a, b = SIGNS.T
    return ((1 + a * xi) * (1 + b * eta) / 4,
            np.column_stack((a * (1 + b * eta), b * (1 + a * xi))) / 4)


def unit(vector):
    return vector / np.linalg.norm(vector)


class Operators:
    def __init__(self, nodes):
        x1, x2, x3, x4 = np.asarray(nodes)
        normal = unit(np.cross(x3 - x1, x4 - x2))
        along = unit(x2 - x1 - normal * ((x2 - x1) @ normal))
        self.frame = np.array([along, np.cross(normal, along), normal])
        self.rotation = np.kron(np.eye(8), self.frame)
        xyz = (nodes - np.mean(nodes, axis=0)) @ self.frame.T
        if np.max(np.abs(xyz[:, 2])) > 1e-10:
            raise ValueError("This reconstruction expects a planar quadrilateral")
        self.xy = xy = xyz[:, :2]
        center = shape(0, 0)[1].T @ xy
        self.center_det = np.linalg.det(center)
        a, b = center[0]
        c, d = center[1]
        f0 = np.array([[a*a, b*c, 2*a*b], [b*c, d*d, 2*c*d],
                       [a*c, b*d, a*d+b*c]])

        edge_rows = np.zeros((4, 24))
        for i, (start, end) in enumerate(((0, 3), (0, 1), (1, 2), (3, 2))):
            dx, dy = xy[end] - xy[start]
            edge_rows[i, 6*start+2] = -0.5
            edge_rows[i, 6*end+2] = 0.5
            for node in (start, end):
                edge_rows[i, 6*node+3:6*node+5] = [-dy/4, dx/4]
        self.tying = edge_rows @ self.rotation
        axis_x, cross, axis_y = np.array([[-1, 1, 1, -1], [1, -1, 1, -1],
                                          [-1, -1, 1, 1]]) @ xy
        alpha = np.arctan(axis_x[1] / axis_x[0])
        beta = np.pi/2 - np.arctan(axis_y[0] / axis_y[1])
        shear_frame = np.array([[np.sin(beta), -np.sin(alpha)],
                                [-np.cos(beta), np.cos(alpha)]])

        self.B, self.G, self.drill, self.weights = [], [], [], []
        corner_dets = [np.linalg.det(shape(*pt)[1].T @ xy) for pt in SIGNS]
        if min(corner_dets) <= 0 or self.center_det <= 0:
            raise ValueError("Nonpositive reference Jacobian")
        for xi, eta in GAUSS:
            N, deriv = shape(xi, eta)
            jacobian = deriv.T @ xy
            weight = np.linalg.det(jacobian)
            dx, dy = np.linalg.solve(jacobian, deriv.T)
            B = np.zeros((8, 24))
            B[0, 0::6], B[1, 1::6] = dx, dy
            B[2, 0::6], B[2, 1::6] = dy, dx
            B[3, 4::6], B[4, 3::6] = dx, -dy
            B[5, 3::6], B[5, 4::6] = -dx, dy
            shear = np.array([(1 - eta)*edge_rows[1] + (1 + eta)*edge_rows[3],
                              (1 - xi)*edge_rows[0] + (1 + xi)*edge_rows[2]])
            shear[0] *= np.linalg.norm(axis_y + xi*cross) / (8*weight)
            shear[1] *= np.linalg.norm(axis_x + eta*cross) / (8*weight)
            B[[7, 6]] = shear_frame @ shear
            drill = np.zeros(24)
            drill[0::6], drill[1::6], drill[5::6] = -dy/2, dx/2, -N
            modes = np.array([[xi, 0, 0, 0, xi*eta], [0, eta, 0, 0, -xi*eta],
                              [0, 0, xi, eta, xi*xi-eta*eta]])
            G = np.zeros((8, 5))
            G[:3] = self.center_det / weight * np.linalg.solve(f0, modes)
            self.B.append(B @ self.rotation)
            self.G.append(G)
            self.drill.append(drill @ self.rotation)
            self.weights.append(weight)
        self.B, self.G, self.drill, self.weights = map(
            np.asarray, (self.B, self.G, self.drill, self.weights))
        self.length = np.sqrt(sum(self.weights))
        self.scale = np.tile([1, 1, 1, self.length, self.length, self.length], 4)

    def strain(self, u, alpha):
        return self.B @ u + self.G @ alpha

    def zero_drill(self, u):
        """Adjust only local normal rotations to cancel all four drill strains."""
        zrot = self.rotation.T[:, 5::6]
        return u - zrot @ np.linalg.solve(self.drill @ zrot, self.drill @ u)


def nodal_target(ops, ex=0., ey=0., xy=0., kx=0., ky=0., kxy=0.,
                 sx=0., sy=0., nonaffine=0.):
    x, y = ops.xy.T
    u = np.zeros((4, 6))
    u[:, 0] = ex*x + xy*y + nonaffine*x*y/ops.length
    u[:, 1] = ey*y - 0.37*nonaffine*x*y/ops.length
    u[:, 2] = sx*x + sy*y - (kx*x*x + ky*y*y + kxy*x*y)/2
    u[:, 3] = -ky*y - kxy*x/2
    u[:, 4] = kx*x + kxy*y/2
    return ops.zero_drill(ops.rotation.T @ u.ravel())
