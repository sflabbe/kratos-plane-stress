"""Use the registered V1 factory and inspect native segmentation samples."""
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.ShellContactApplication as SCA

from scripts.taskc01b.generate import ELEMENT
from scripts.taskc01b.observe import DOFS, native, rhs, wrench
from scripts.taskc02.oracle import Contact
from tests.test_stock_shell_contact import utility

REACTIONS = (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z, KM.REACTION_MOMENT_X,
             KM.REACTION_MOMENT_Y, KM.REACTION_MOMENT_Z)


def samples(slave_xyz, master_xyz, normal, origin, frame):
    model = KM.Model()
    part = model.CreateModelPart("Faces")
    prop = part.CreateNewProperties(1)
    faces = []
    for xyz, n in ((slave_xyz, -normal), (master_xyz, normal)):
        ids = []
        for point in xyz:
            i = len(part.Nodes)+1
            part.CreateNewNode(i, *point)
            ids.append(i)
        face = part.CreateNewCondition(f"SurfaceCondition3D{len(ids)}N", len(faces)+1, ids, prop)
        face.SetValue(KM.NORMAL, KM.Array3(n.tolist()))
        faces.append(face)
    rule = utility(len(slave_xyz), len(master_xyz), order=4)
    gp = KM.Matrix()
    rule.TestGetExactIntegration(*faces, gp)
    xyw = []
    for i in range(gp.Size1()):
        x = faces[0].GetGeometry().GlobalCoordinates(KM.Array3([gp[i, 0], gp[i, 1], 0.]))
        local = (np.asarray(list(x))-origin) @ frame
        xyw.append([*local[:2], gp[i, 2]])
    return np.asarray(xyw).reshape(-1, 3), rule.TestGetExactAreaIntegration(*faces)


class Fixture:
    def __init__(self, slave, master, thickness=(4., 2.), gap=.03, penalties=(2., 1., .3),
                 frame=None, origin=None, second=False):
        frame = np.eye(3) if frame is None else frame
        origin = np.zeros(3) if origin is None else np.asarray(origin)
        self.frame, self.origin = frame, origin
        self.penalties = penalties
        self.thickness = thickness
        self.normal = frame[:, 2]
        self.local_xy = np.r_[slave, master]
        self.ns, self.nm = len(slave), len(master)
        separation = sum(thickness)/2+gap
        self.reference = Contact(slave, master, thickness, separation, penalties)
        coordinates = [np.c_[slave, np.full(len(slave), separation)], np.c_[master, np.zeros(len(master))]]
        self.xyz = np.concatenate(coordinates) @ frame.T + origin
        self.model = KM.Model()
        self.part = self.model.CreateModelPart("Probe", 2)
        for var in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT):
            self.part.AddNodalSolutionStepVariable(var)
        self.info = self.part.ProcessInfo
        self.info[KM.IS_RESTARTED] = False
        for side, h in enumerate(thickness, 1):
            self.part.CreateNewProperties(side)[KM.THICKNESS] = h
        prop = self.part.CreateNewProperties(3)
        prop[KM.INITIAL_PENALTY], prop[SCA.SHELL_CONTACT_TANGENTIAL_PENALTY], prop[KM.FRICTION_COEFFICIENT] = penalties
        self.condition, self.nodes = self.add_pair(1)
        self.raw, self.cell_area = samples(
            self.xyz[:self.ns]+frame @ self.reference.rs, self.xyz[self.ns:]+frame @ self.reference.rm,
            self.normal, origin, frame)
        self.reference.set_samples(self.raw)
        if second:
            self.other, self.other_nodes = self.add_pair(2)

    def add_pair(self, pair):
        nodes = []
        ids = []
        for gi, shape_xyz in enumerate((self.xyz[:self.ns], self.xyz[self.ns:]), 1):
            element_id = 2*pair+gi
            ids.append(element_id)
            new_nodes = []
            for xyz in shape_xyz:
                nid = len(self.part.Nodes)+1
                node = self.part.CreateNewNode(nid, *xyz)
                for d, (var, reaction) in enumerate(zip(DOFS, REACTIONS)):
                    node.AddDof(var, reaction)
                    node.GetDof(var).EquationId = 6*nid+d
                new_nodes.append(node)
            code = ELEMENT["tri" if len(shape_xyz) == 3 else "quad"]
            self.part.CreateNewElement(code, element_id, [n.Id for n in new_nodes], self.part.GetProperties()[gi])
            nodes.extend(new_nodes)
        condition = SCA.AddFixedPairShellContactCondition(self.part, 100+pair, *ids, 3)
        condition.Initialize(self.info)
        return condition, nodes

    def assign(self, q, *, second=False):
        nodes = self.other_nodes if second else self.nodes
        q = np.asarray(q).reshape(len(nodes), 2, 3) @ self.frame.T
        for node, values in zip(nodes, q.reshape(-1, 6)):
            for var, value in zip(DOFS, values):
                node.SetSolutionStepValue(var, float(value))

    def response(self, combined=True):
        lhs, res = native.local(self.condition, self.info, combined)
        return np.asarray(res), np.asarray(lhs)

    def finalize(self, *, second=False):
        native.finalize_condition(self.other if second else self.condition, self.info)

    def local_rhs(self, *, second=False):
        actual = rhs(self.other if second else self.condition, self.info)
        return (actual.reshape(-1, 3) @ self.frame).ravel()

    def local_matrix(self, matrix):
        return np.einsum("ab,ibjc,cd->iajd", self.frame.T,
                         matrix.reshape(-1, 3, len(matrix)//3, 3), self.frame).reshape(matrix.shape)
