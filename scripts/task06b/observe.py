"""Use the standard static solver with observations at its normal lifecycle points."""
import re
import time

import numpy as np

from BenchmarkSetup import BenchmarkAnalysis, DOFS, KM, SMA
from definitions import DP, E, FY, G, LAWS, NU, scales
from kratos_section import SectionNative
from reference import StructuralReference, rule
from verification.scientific_reference import modal_be_step


def different_scalar_fields(text, prefix, count):
    return np.column_stack([scalar_field(text, f"{prefix}{i}") for i in range(count)])


def scalar_field(text, key):
    return [float(v) for v in re.findall(rf'"{key}"\n([^\n]+)', text)]


def vector_field(text, key, dimension, dynamic=True):
    head = f'"{key}"\n' + (f'"size"\n{dimension}\n' if dynamic else "")
    pattern = re.escape(head) + r'"E"\n([^\n]+)\n' * dimension
    return np.asarray([[float(x) for x in values] for values in re.findall(pattern, text)])


def committed_layers(snapshot, law, layers, surface_points):
    """Observe the active wrapper instances under derived ConstitutiveLawVector."""
    for element in snapshot.split('"ConstitutiveLawVector"\n')[1:]:
        for section in element.split('"ConstitutiveLaws"\n')[1:surface_points+1]:
            if law == "P":
                strain = vector_field(section, "CommittedStrain", 3)
                stress = vector_field(section, "CommittedStress", 3)
                alpha = scalar_field(section, "EquivalentPlasticStrain")
                diss = scalar_field(section, "PlasticDissipation")
            elif law == "C":
                strain = different_scalar_fields(section, "CommittedInPlaneStrain", 3)
                stress = different_scalar_fields(section, "CommittedStress", 2)
                stress = np.column_stack((stress, scalar_field(section, "CommittedStress3")))
                alpha = scalar_field(section, "CommittedAlpha")
                diss = scalar_field(section, "CommittedPlasticDissipation")
            else:
                continue
            if len(strain) != layers or len(alpha) != layers:
                raise ValueError(f"{law}: wrong serialized layer or surface point count")
            yield strain, stress, alpha, diss


def mises(s):
    x, y, t = np.moveaxis(s, -1, 0)
    return np.sqrt(x*x-x*y+y*y+3*t*t)


class Observation(BenchmarkAnalysis):
    def __init__(self, directory, native, snapshot, mode):
        super().__init__(directory)
        self.mode = mode
        self.snapshot = snapshot
        self.skyline = native.Skyline()
        solver = self._GetSolver()
        if mode != "timing":
            settings = solver.settings
            self.criteria = native.Criteria(settings["residual_relative_tolerance"].GetDouble(),
                                            settings["residual_absolute_tolerance"].GetDouble())
            solver._CreateConvergenceCriterion = lambda: self.criteria
        solver._CreateLinearSolver = lambda: self.skyline
        self.case = self.benchmark["case"]
        self.law = self.benchmark["law"]
        self.layers = self.benchmark["layers"]
        self.z, self.weights = rule(self.benchmark["thickness"], self.layers)
        self.ref = StructuralReference(self.case, self.law, self.layers)
        self.response = []
        self.equilibrium = []
        self.newton = []
        self.history = []
        self.energy = []
        self.previous_vectors = None
        self.previous_layers = None
        self.replay_stress = None
        self.section = (SectionNative(LAWS[self.law], self.benchmark["thickness"], self.layers)
                        if self.case == "B02" and self.law in ("P", "C") and mode == "full" else None)
        self.external_work = 0.
        self.internal_work = 0.
        self.timing = dict(init_s=0., solve_s=0., finalize_steps_s=0., setup_predict_s=0.,
                           output_postprocess_s=0.)

    def Initialize(self):
        start = time.perf_counter()
        super().Initialize()
        self.timing["init_s"] = time.perf_counter() - start

    def InitializeSolutionStep(self):
        self.step_start = time.perf_counter()
        super().InitializeSolutionStep()

    def SolveStep(self):
        start = time.perf_counter()
        self.timing["setup_predict_s"] += start-self.step_start
        old_count = self.skyline.calls
        try:
            ok = super().SolveStep()
        except RuntimeError as err:
            self.solver_error = str(err)
            print(f"Solver exception at step {self.step}: {err}", flush=True)
            ok = False
        self.timing["solve_s"] += time.perf_counter()-start
        if self.mode != "timing":
            entries = self.criteria.iterations
            initial = entries[0].residual if entries else None
            for entry in entries:
                self.newton.append(dict(step=self.step, iteration=entry.number,
                    status="accepted" if ok else "rejected", converged=entry.converged,
                    residual_solver_L2=entry.residual, initial_residual_solver_L2=initial,
                    residual_ratio=entry.residual/initial if initial else None,
                    translation_increment_L2_mm=entry.du, rotation_increment_L2_rad=entry.dr,
                    linear_solver_calls_step=self.skyline.calls-old_count,
                    axial_force_N=self.load["commands"][0], extension_mm=self.load["commands"][1],
                    shear_traction_MPa=self.load["commands"][2], rotation_rad=self.load["commands"][3],
                    end_moment_Nmm=self.load["commands"][4], pressure_MPa=self.load["commands"][5],
                    cutbacks=0, retries=0))
        return ok

    def FinalizeSolutionStep(self):
        start = time.perf_counter()
        super().FinalizeSolutionStep()
        self.timing["finalize_steps_s"] += time.perf_counter()-start

    def OutputSolutionStep(self):
        start = time.perf_counter()
        super().OutputSolutionStep()
        if self.mode != "timing":
            self.collect()
        self.timing["output_postprocess_s"] += time.perf_counter()-start

    def collect(self):
        nodes = list(self.part.Nodes)
        nx, ny = self.benchmark["mesh"]
        L, b, h, ky, my = scales(self.case)
        fy = FY*b*h
        flags = np.array([[node.IsFixed(dof) for dof in DOFS] for node in nodes])
        initial = np.array([[n.X0, n.Y0, n.Z0] for n in nodes])
        U = np.array([list(n.GetSolutionStepValue(KM.DISPLACEMENT)) for n in nodes])
        R = np.array([list(n.GetSolutionStepValue(KM.ROTATION)) for n in nodes])
        forces = np.array([self.current_force[n.Id] for n in nodes])
        moments = np.array([self.current_moment[n.Id] for n in nodes])
        reactions = np.array([list(n.GetSolutionStepValue(KM.REACTION)) for n in nodes])
        reaction_moments = np.array([list(n.GetSolutionStepValue(KM.REACTION_MOMENT)) for n in nodes])
        reactions *= flags[:, :3]
        reaction_moments *= flags[:, 3:]
        # Kratos reactions on constrained equations already subtract applied loads.
        total_force, total_moment = forces + reactions, moments + reaction_moments
        positions = initial + U if self.case == "CRB" else initial
        force_balance = total_force.sum(axis=0)
        moment_balance = (total_moment + np.cross(positions, total_force)).sum(axis=0)
        ij = [self.mesh_nodes[n.Id] for n in nodes]
        left = [p for p, (i, _) in enumerate(ij) if i == 0]
        right = [p for p, (i, _) in enumerate(ij) if i == nx]
        top = [p for p, (_, j) in enumerate(ij) if j == ny]
        bottom = [p for p, (_, j) in enumerate(ij) if j == 0]
        center = ij.index((nx//2, ny//2))
        rhs = self.criteria.iterations[-1].residual
        self.equilibrium.append(dict(step=self.step, force_x_N=force_balance[0],
            force_y_N=force_balance[1], force_z_N=force_balance[2], moment_x_Nmm=moment_balance[0],
            moment_y_Nmm=moment_balance[1], moment_z_Nmm=moment_balance[2],
            force_over_Fy=max(abs(force_balance))/fy, moment_over_FyL=max(abs(moment_balance))/(fy*L),
            reaction_x_N=reactions[:, 0].sum(), reaction_z_N=reactions[:, 2].sum(),
            support_moment_y_Nmm=(reaction_moments[left] +
                                   np.cross(positions[left], reactions[left]))[:, 1].sum(),
            free_residual_solver_L2=rhs))
        axial, extension, shear, rotation, moment, pressure = self.load["commands"]
        tip_moment = total_moment[right, 1].sum()
        tip_rotation = R[right, 1].mean()
        row = dict(step=self.step, **{k: self.load[k] for k in ("segment", "endpoint")},
                   elements=self.part.NumberOfElements(), nodes=len(nodes), free_dofs=int((~flags).sum()),
                   Fx_N=total_force[right, 0].sum(), Fz_N=forces[:, 2].sum(), My_Nmm=tip_moment,
                   U_mm=U[right, 0].mean(), V_mm=U[top, 1].mean()-U[bottom, 1].mean(),
                   shear_tip_mm=U[right, 1].mean()-U[left, 1].mean(),
                   W_mm=U[center, 2] if self.case == "P01" else U[right, 2].mean(),
                   Ry_rad=tip_rotation, k_per_mm=tip_rotation/L,
                   left_My_Nmm=self.equilibrium[-1]["support_moment_y_Nmm"],
                   pressure_MPa=pressure, shear_traction_MPa=shear,
                   final_residual_solver_L2=rhs, iterations=self.criteria.iterations[-1].number)
        row.update(self.ref.advance(self.load["commands"]))
        row["surface_points"] = row["elements"] * (4 if self.benchmark["family"] == "MITC4" else 3)
        self.response.append(row)
        vectors = (U, R, total_force, total_moment)
        old = self.previous_vectors or tuple(np.zeros_like(v) for v in vectors)
        self.external_work += (np.sum((U-old[0])*(total_force+old[2])) +
                               np.sum((R-old[1])*(total_moment+old[3]))) / 2
        self.previous_vectors = vectors
        if self.law in ("P", "C") and self.mode == "full":
            self.collect_layers(row, L, b, h)

    def collect_layers(self, row, L, b, h):
        snap = self.snapshot(self.part).decode()
        if self.case == "CRB":
            fields = re.findall(r'"QN_conv"\n(.*?)"RV_conv"\n', snap, flags=re.S)
            actual = np.vstack([vector_field(field, "mQuaternionValues", 4, dynamic=False)
                                for field in fields])
            rotation = np.array([n.GetSolutionStepValue(KM.ROTATION_Y)
                                 for el in self.part.Elements for n in el.GetGeometry()])
            expected = np.column_stack((rotation*0, np.sin(rotation/2), rotation*0, np.cos(rotation/2)))
            orientation_error = np.minimum(np.linalg.norm(actual-expected, axis=1),
                                           np.linalg.norm(actual+expected, axis=1))
            row["quaternion_orientation_error"] = float(orientation_error.max())
            row["quaternion_norm_error"] = float(np.max(np.abs(np.linalg.norm(actual, axis=1)-1)))
        ne = self.part.NumberOfElements()
        n_gp = 4 if self.benchmark["family"] == "MITC4" else 3
        points = list(committed_layers(snap, self.law, self.layers, n_gp))
        if len(points) != n_gp*ne:
            raise RuntimeError(f"Unable to map {len(points)} sections to {ne} elements")
        strain, stress, alpha, diss = map(np.array, zip(*points))
        curvature = (strain[:, 0]-strain[:, -1])/h
        n = stress.transpose(0, 2, 1) @ self.weights
        m = stress.transpose(0, 2, 1) @ (self.z*self.weights)
        # The regular affine cells have equal weights within each element.
        volume = L*b/len(points)*self.weights
        ex = ((stress[:, :, 0]-NU*stress[:, :, 1])/E)
        ey = ((stress[:, :, 1]-NU*stress[:, :, 0])/E)
        g = stress[:, :, 2]/G
        elastic = np.sum((stress[:, :, 0]*ex + stress[:, :, 1]*ey +
                          stress[:, :, 2]*g)*volume)*.5
        plastic = np.sum(diss*volume)
        old_strain, old_stress, old_alpha = self.previous_layers or (
            np.zeros_like(strain), np.zeros_like(stress), np.zeros_like(alpha))
        if self.replay_stress is None:
            self.replay_stress = np.zeros_like(stress)
        predictor = self.replay_stress + (strain-old_strain) @ np.array(
            [[DP, NU*DP, 0.], [NU*DP, DP, 0.], [0., 0., G]])
        for i, j in np.argwhere(mises(predictor) > FY):
            step = modal_be_step(self.replay_stress[i, j], old_strain[i, j], strain[i, j], E, NU, FY)
            predictor[i, j] = step["stress"]
        row["local_modal_stress_error_MPa"] = np.max(np.abs(stress-predictor))
        self.replay_stress = predictor
        if self.section is not None:
            membrane = (strain[0, 0]+strain[0, -1])/2
            q = [*membrane, *curvature[0], 0., 0.]
            self.section.init_step(step=self.step)
            _, tangent = self.section.response(q)
            row["native_section_dN_dk_replay_Nmm"] = b*tangent[0][3]
            self.section.commit(q)
        self.internal_work += np.sum((strain-old_strain)*(stress+old_stress)*volume[:, None])*.5
        self.previous_layers = strain, stress, alpha
        active = alpha > 1e-10
        flow = alpha-old_alpha > 1e-10
        row.update(sxx_mean_MPa=stress[:, :, 0].mean(), syy_max_abs_MPa=np.abs(stress[:, :, 1]).max(),
                   Nxx_mean_N_per_mm=n[:, 0].mean(), Nyy_mean_N_per_mm=n[:, 1].mean(),
                   Nxy_mean_N_per_mm=n[:, 2].mean(), Mxx_mean_Nmm_per_mm=m[:, 0].mean(),
                   Myy_mean_Nmm_per_mm=m[:, 1].mean(), Mxy_mean_Nmm_per_mm=m[:, 2].mean(),
                   curvature_min_per_mm=curvature[:, 0].min(), curvature_max_per_mm=curvature[:, 0].max(),
                   material_points=int(alpha.size), yielded_points=int(active.sum()),
                   flowing_points=int(flow.sum()), yielded_sections=int(active.any(axis=1).sum()),
                   alpha_max=alpha.max(), max_mises_MPa=mises(stress).max(), surface_points=n_gp*ne)
        if self.case == "P01":
            row["stress_reference_status"] = "structural_increment_refinement_only"
            nx, ny = self.benchmark["mesh"]
            cell = np.repeat(np.arange(nx*ny), len(points)//(nx*ny))
            central = ((np.abs((cell % nx + .5)/nx-.5) <= .25) &
                       (np.abs((cell // nx + .5)/ny-.5) <= .25))
            row["yielded_central_sections"] = int(active[central].any(axis=1).sum())
            row["yielded_outer_sections"] = int(active[~central].any(axis=1).sum())
        else:
            error = np.abs(stress-self.ref.layers.stress)
            row["homogeneous_stress_error_MPa"] = error.max()
            row["section_Nxx_error_N_per_mm"] = np.abs(n[:, 0]-self.weights@self.ref.layers.stress[:, 0]).max()
            row["section_Mxx_error_Nmm_per_mm"] = np.abs(m[:, 0]-(self.weights*self.z)@self.ref.layers.stress[:, 0]).max()
        self.energy.append(dict(step=self.step, external_work_Nmm=self.external_work,
            membrane_bending_internal_trapezoid_Nmm=self.internal_work,
            membrane_bending_recoverable_Nmm=elastic, committed_plastic_dissipation_Nmm=plastic,
            external_minus_material_trapezoid_Nmm=self.external_work-self.internal_work,
            material_trapezoid_minus_energy_and_dissipation_Nmm=self.internal_work-elastic-plastic,
            transverse_shear_drilling_energy="unavailable"))
        for layer, z in enumerate(self.z):
            self.history.append(dict(step=self.step, layer=layer, z_mm=z,
                section_count=len(points), plastic_sections=int(active[:, layer].sum()),
                flowing_sections=int(flow[:, layer].sum()), min_sxx_MPa=stress[:, layer, 0].min(),
                max_sxx_MPa=stress[:, layer, 0].max(), max_alpha=alpha[:, layer].max(),
                min_alpha=alpha[:, layer].min(), max_dissipation_MPa=diss[:, layer].max()))
        if (self.benchmark["family"] == "MITC4" and self.case in ("B01", "P01") and
                self.step == len(self.benchmark["path"])):
            element = list(self.part.Elements)[ne//2]
            public = np.asarray(element.CalculateOnIntegrationPoints(
                SMA.VON_MISES_STRESS_TOP_SURFACE, self.part.ProcessInfo))
            assembly = mises(stress[ne//2*n_gp:(ne//2+1)*n_gp, 0])
            if len(public) == n_gp:
                row["public_top_mises_max_difference_MPa"] = np.max(np.abs(public-assembly))
                row["public_top_mises_element"] = element.Id

    def timing_record(self):
        return dict(**self.timing, linear_solve_s=self.skyline.seconds,
                    linear_solver_calls=self.skyline.calls,
                    nonlinear_total_s=sum(self.timing[k] for k in
                                          ("solve_s", "finalize_steps_s", "setup_predict_s")),
                    combined_assembly_constitutive_s="unavailable",
                    element_assembly_s="unavailable", global_assembly_s="unavailable")
