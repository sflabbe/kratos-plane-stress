#include "custom_constitutive/plane_stress_j2_elastoplastic_law.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "constitutive_laws_application_variables.h"
#include "shell_constitutive_laws_application_variables.h"
#include "includes/variables.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{
namespace
{

using Tensor = PlaneStressJ2ElastoPlasticLaw::Tensor;

const std::array<Tensor, 6> EngineeringTensorBases = {{
    {{1.0, 0.0, 0.0, 0.0, 0.0, 0.0}},
    {{0.0, 1.0, 0.0, 0.0, 0.0, 0.0}},
    {{0.0, 0.0, 1.0, 0.0, 0.0, 0.0}},
    {{0.0, 0.0, 0.0, 0.5, 0.0, 0.0}},
    {{0.0, 0.0, 0.0, 0.0, 0.5, 0.0}},
    {{0.0, 0.0, 0.0, 0.0, 0.0, 0.5}},
}};

bool IsFinite(const Tensor& rTensor)
{
    return std::all_of(rTensor.begin(), rTensor.end(), [](const double Value) {
        return std::isfinite(Value);
    });
}

} // unnamed namespace

ConstitutiveLaw::Pointer PlaneStressJ2ElastoPlasticLaw::Clone() const
{
    return Kratos::make_shared<PlaneStressJ2ElastoPlasticLaw>(*this);
}

void PlaneStressJ2ElastoPlasticLaw::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mOptions.Set(ConstitutiveLaw::PLANE_STRESS_LAW, true);
    rFeatures.mOptions.Set(ConstitutiveLaw::INFINITESIMAL_STRAINS, true);
    rFeatures.mOptions.Set(ConstitutiveLaw::ISOTROPIC, true);
    rFeatures.mStrainSize = 3;
    rFeatures.mSpaceDimension = 2;
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
}

void PlaneStressJ2ElastoPlasticLaw::InitializeMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    (void)rMaterialProperties;
    (void)rElementGeometry;
    (void)rShapeFunctionsValues;
    mCommittedState = State{};
    mTrialResult = LocalResult{};
    mTrialIsValid = false;
    mTotalConstitutiveCalls = 0;
    mTotalElasticCalls = 0;
    mTotalPlasticCalls = 0;
    mTotalLocallySubsteppedCalls = 0;
    mTotalLocalSubsteps = 0;
    mMaximumSubstepDepth = 0;
    mMaximumPlaneStressIterations = 0;
    mTotalTangentFallbackCalls = 0;
    mTotalBracketFallbackCalls = 0;
    mMaterialIntegrationWallTime = 0.0;
}

void PlaneStressJ2ElastoPlasticLaw::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    InitializeMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
}

PlaneStressJ2ElastoPlasticLaw::Material
PlaneStressJ2ElastoPlasticLaw::ReadMaterial(const Properties& rProperties)
{
    Material material;
    material.youngs_modulus = rProperties[YOUNG_MODULUS];
    material.poisson_ratio = rProperties[POISSON_RATIO];
    material.yield_stress = rProperties[YIELD_STRESS];
    material.hardening_modulus = rProperties.Has(SHELL_CL_ISOTROPIC_HARDENING_MODULUS)
        ? rProperties[SHELL_CL_ISOTROPIC_HARDENING_MODULUS]
        : 0.0;

    KRATOS_ERROR_IF_NOT(std::isfinite(material.youngs_modulus) && material.youngs_modulus > 0.0)
        << "INVALID_MATERIAL_PARAMETER: YOUNG_MODULUS must be finite and positive" << std::endl;
    KRATOS_ERROR_IF_NOT(
        std::isfinite(material.poisson_ratio) &&
        material.poisson_ratio > -1.0 && material.poisson_ratio < 0.5)
        << "INVALID_MATERIAL_PARAMETER: POISSON_RATIO must be finite and in (-1, 0.5)" << std::endl;
    KRATOS_ERROR_IF_NOT(std::isfinite(material.yield_stress) && material.yield_stress > 0.0)
        << "INVALID_MATERIAL_PARAMETER: YIELD_STRESS must be finite and positive" << std::endl;
    KRATOS_ERROR_IF_NOT(std::isfinite(material.hardening_modulus) && material.hardening_modulus >= 0.0)
        << "INVALID_MATERIAL_PARAMETER: SHELL_CL_ISOTROPIC_HARDENING_MODULUS must be finite and non-negative"
        << std::endl;

    material.shear_modulus = material.youngs_modulus / (2.0 * (1.0 + material.poisson_ratio));
    material.lame_lambda = material.youngs_modulus * material.poisson_ratio /
        ((1.0 + material.poisson_ratio) * (1.0 - 2.0 * material.poisson_ratio));
    return material;
}

PlaneStressJ2ElastoPlasticLaw::PublicVector
PlaneStressJ2ElastoPlasticLaw::ReadPublicStrain(Parameters& rValues)
{
    const auto& r_strain = rValues.GetStrainVector();
    KRATOS_ERROR_IF(r_strain.size() != 3)
        << "PlaneStressJ2ElastoPlasticLaw requires [eps_xx, eps_yy, gamma_xy], got size "
        << r_strain.size() << std::endl;
    KRATOS_ERROR_IF_NOT(
        std::isfinite(r_strain[0]) &&
        std::isfinite(r_strain[1]) &&
        std::isfinite(r_strain[2]))
        << "NONFINITE_STATE: public in-plane strain contains NaN or Inf" << std::endl;
    return {{r_strain[0], r_strain[1], r_strain[2]}};
}

PlaneStressJ2ElastoPlasticLaw::Tensor
PlaneStressJ2ElastoPlasticLaw::PublicToTensor(
    const PublicVector& rStrain,
    const double EpsilonZZ)
{
    return {{rStrain[0], rStrain[1], EpsilonZZ, 0.5 * rStrain[2], 0.0, 0.0}};
}

PlaneStressJ2ElastoPlasticLaw::Tensor
PlaneStressJ2ElastoPlasticLaw::Add(const Tensor& rA, const Tensor& rB)
{
    Tensor result{};
    for (SizeType i = 0; i < result.size(); ++i) {
        result[i] = rA[i] + rB[i];
    }
    return result;
}

PlaneStressJ2ElastoPlasticLaw::Tensor
PlaneStressJ2ElastoPlasticLaw::Subtract(const Tensor& rA, const Tensor& rB)
{
    Tensor result{};
    for (SizeType i = 0; i < result.size(); ++i) {
        result[i] = rA[i] - rB[i];
    }
    return result;
}

PlaneStressJ2ElastoPlasticLaw::Tensor
PlaneStressJ2ElastoPlasticLaw::Scale(const double Factor, const Tensor& rA)
{
    Tensor result{};
    for (SizeType i = 0; i < result.size(); ++i) {
        result[i] = Factor * rA[i];
    }
    return result;
}

double PlaneStressJ2ElastoPlasticLaw::Trace(const Tensor& rA)
{
    return rA[0] + rA[1] + rA[2];
}

PlaneStressJ2ElastoPlasticLaw::Tensor
PlaneStressJ2ElastoPlasticLaw::Deviator(const Tensor& rA)
{
    const double mean = Trace(rA) / 3.0;
    return {{rA[0] - mean, rA[1] - mean, rA[2] - mean, rA[3], rA[4], rA[5]}};
}

double PlaneStressJ2ElastoPlasticLaw::DoubleContract(
    const Tensor& rA,
    const Tensor& rB)
{
    return rA[0] * rB[0] + rA[1] * rB[1] + rA[2] * rB[2] +
        2.0 * (rA[3] * rB[3] + rA[4] * rB[4] + rA[5] * rB[5]);
}

double PlaneStressJ2ElastoPlasticLaw::VonMises(const Tensor& rStress)
{
    const Tensor deviator = Deviator(rStress);
    return std::sqrt(std::max(0.0, 1.5 * DoubleContract(deviator, deviator)));
}

PlaneStressJ2ElastoPlasticLaw::Tensor
PlaneStressJ2ElastoPlasticLaw::ElasticAction(
    const Material& rMaterial,
    const Tensor& rStrain)
{
    const double trace = Trace(rStrain);
    const double two_g = 2.0 * rMaterial.shear_modulus;
    return {{
        rMaterial.lame_lambda * trace + two_g * rStrain[0],
        rMaterial.lame_lambda * trace + two_g * rStrain[1],
        rMaterial.lame_lambda * trace + two_g * rStrain[2],
        two_g * rStrain[3],
        two_g * rStrain[4],
        two_g * rStrain[5],
    }};
}

PlaneStressJ2ElastoPlasticLaw::Update3D
PlaneStressJ2ElastoPlasticLaw::RadialReturn3D(
    const Tensor& rTargetStrain,
    const State& rPrevious,
    const Material& rMaterial)
{
    Update3D result;
    const Tensor elastic_trial = Subtract(rTargetStrain, rPrevious.plastic_strain);
    const Tensor stress_trial = ElasticAction(rMaterial, elastic_trial);
    const Tensor deviator_trial = Deviator(stress_trial);
    const double q_trial = VonMises(stress_trial);
    const double sigma_y_n = rMaterial.yield_stress + rMaterial.hardening_modulus * rPrevious.alpha;
    const double stress_scale = std::max({rMaterial.yield_stress, q_trial, 1.0});

    result.state = rPrevious;
    if (q_trial - sigma_y_n <= LocalTolerance * stress_scale) {
        result.state.stress = stress_trial;
        result.equivalent_stress = q_trial;
        result.plastic = false;
        for (SizeType column = 0; column < EngineeringTensorBases.size(); ++column) {
            result.tangent_columns[column] = ElasticAction(rMaterial, EngineeringTensorBases[column]);
        }
        return result;
    }

    const double denominator = 3.0 * rMaterial.shear_modulus + rMaterial.hardening_modulus;
    const double delta_lambda = (q_trial - sigma_y_n) / denominator;
    if (!std::isfinite(delta_lambda) || delta_lambda < 0.0 || q_trial <= 0.0) {
        throw std::runtime_error("NONFINITE_STATE");
    }
    const Tensor normal = Scale(1.5 / q_trial, deviator_trial);
    result.state.stress = Subtract(
        stress_trial,
        Scale(2.0 * rMaterial.shear_modulus * delta_lambda, normal));
    result.state.plastic_strain = Add(rPrevious.plastic_strain, Scale(delta_lambda, normal));
    result.state.alpha = rPrevious.alpha + delta_lambda;
    const double sigma_y_new = rMaterial.yield_stress +
        rMaterial.hardening_modulus * result.state.alpha;
    result.state.plastic_dissipation = rPrevious.plastic_dissipation +
        0.5 * (sigma_y_n + sigma_y_new) * delta_lambda;
    result.equivalent_stress = VonMises(result.state.stress);
    result.plastic = true;

    for (SizeType column = 0; column < EngineeringTensorBases.size(); ++column) {
        const Tensor ds_trial = ElasticAction(rMaterial, EngineeringTensorBases[column]);
        const Tensor ds_dev = Deviator(ds_trial);
        const double dq = DoubleContract(normal, ds_dev);
        const double d_lambda = dq / denominator;
        const Tensor d_normal = Scale(
            1.5 / q_trial,
            Subtract(ds_dev, Scale(dq / q_trial, deviator_trial)));
        result.tangent_columns[column] = Subtract(
            ds_trial,
            Scale(
                2.0 * rMaterial.shear_modulus,
                Add(Scale(d_lambda, normal), Scale(delta_lambda, d_normal))));
    }

    if (!IsFinite(result.state.stress) || !IsFinite(result.state.plastic_strain) ||
        !std::isfinite(result.state.alpha) || !std::isfinite(result.state.plastic_dissipation)) {
        throw std::runtime_error("NONFINITE_STATE");
    }
    return result;
}

PlaneStressJ2ElastoPlasticLaw::Tangent3
PlaneStressJ2ElastoPlasticLaw::CondensePlaneStressTangent(const Update3D& rUpdate)
{
    const double c_zz = rUpdate.tangent_columns[2][2];
    const double guard = 32.0 * std::numeric_limits<double>::epsilon() * std::max(std::abs(c_zz), 1.0);
    if (!std::isfinite(c_zz) || std::abs(c_zz) <= guard) {
        throw std::runtime_error("PLANE_STRESS_JACOBIAN_UNUSABLE");
    }
    const std::array<SizeType, 3> indices = {{0, 1, 3}};
    Tangent3 tangent{};
    for (SizeType row = 0; row < 3; ++row) {
        for (SizeType column = 0; column < 3; ++column) {
            const SizeType i = indices[row];
            const SizeType j = indices[column];
            tangent[row][column] = rUpdate.tangent_columns[j][i] -
                rUpdate.tangent_columns[2][i] * rUpdate.tangent_columns[j][2] / c_zz;
        }
    }
    return tangent;
}

PlaneStressJ2ElastoPlasticLaw::LocalResult
PlaneStressJ2ElastoPlasticLaw::MakeLocalResult(
    const Update3D& rUpdate,
    const PublicVector& rTarget,
    const double EpsilonZZ,
    const Material& rMaterial,
    const int Iterations,
    const bool BracketFallbackUsed)
{
    LocalResult result;
    Update3D accepted = rUpdate;
    accepted.state.epsilon_zz = EpsilonZZ;
    accepted.state.in_plane_strain = rTarget;
    result.state = accepted.state;
    result.tangent = CondensePlaneStressTangent(accepted);
    result.equivalent_stress = accepted.equivalent_stress;
    result.plane_stress_iterations = Iterations;
    result.bracket_fallback_used = BracketFallbackUsed;
    const double sigma_y = rMaterial.yield_stress + rMaterial.hardening_modulus * accepted.state.alpha;
    const double stress_scale = std::max({rMaterial.yield_stress, accepted.equivalent_stress, 1.0});
    result.plane_stress_residual = std::abs(accepted.state.stress[2]) / stress_scale;
    result.yield_residual = accepted.plastic
        ? std::abs(accepted.equivalent_stress - sigma_y) / stress_scale
        : 0.0;
    return result;
}

double PlaneStressJ2ElastoPlasticLaw::EpsilonZZPredictor(
    const PublicVector& rTarget,
    const State& rPrevious,
    const Material& rMaterial)
{
    const double delta_sum = (rTarget[0] - rPrevious.in_plane_strain[0]) +
        (rTarget[1] - rPrevious.in_plane_strain[1]);
    return rPrevious.epsilon_zz -
        rMaterial.poisson_ratio / (1.0 - rMaterial.poisson_ratio) * delta_sum;
}

PlaneStressJ2ElastoPlasticLaw::LocalResult
PlaneStressJ2ElastoPlasticLaw::NewtonPlaneStress(
    const PublicVector& rTarget,
    const State& rPrevious,
    const Material& rMaterial)
{
    double epsilon_zz = EpsilonZZPredictor(rTarget, rPrevious, rMaterial);
    Update3D accepted;
    bool converged = false;
    int accepted_iterations = 0;

    for (int iteration = 1; iteration <= MaximumPlaneStressIterations; ++iteration) {
        const Update3D update = RadialReturn3D(PublicToTensor(rTarget, epsilon_zz), rPrevious, rMaterial);
        const double residual = update.state.stress[2];
        const double stress_scale = std::max({rMaterial.yield_stress, update.equivalent_stress, 1.0});
        if (std::abs(residual) / stress_scale <= LocalTolerance) {
            accepted = update;
            accepted_iterations = iteration;
            converged = true;
            break;
        }
        const double jacobian = update.tangent_columns[2][2];
        const double guard = 32.0 * std::numeric_limits<double>::epsilon() *
            std::max(std::abs(jacobian), 1.0);
        if (!std::isfinite(jacobian) || std::abs(jacobian) <= guard) {
            throw std::runtime_error("PLANE_STRESS_JACOBIAN_UNUSABLE");
        }
        const double proposal = epsilon_zz - residual / jacobian;
        if (!std::isfinite(proposal)) {
            throw std::runtime_error("NONFINITE_STATE");
        }

        bool accepted_step = false;
        double damping = 1.0;
        for (int backtrack = 0; backtrack < 12; ++backtrack) {
            const double candidate = epsilon_zz + damping * (proposal - epsilon_zz);
            const Update3D candidate_update = RadialReturn3D(
                PublicToTensor(rTarget, candidate), rPrevious, rMaterial);
            const double candidate_residual = std::abs(candidate_update.state.stress[2]);
            if (std::isfinite(candidate_residual) && candidate_residual < std::abs(residual)) {
                epsilon_zz = candidate;
                accepted_step = true;
                break;
            }
            damping *= 0.5;
        }
        if (!accepted_step) {
            throw std::runtime_error("PLANE_STRESS_NEWTON_STAGNATION");
        }
    }
    if (!converged) {
        throw std::runtime_error("PLANE_STRESS_NEWTON_MAX_ITER");
    }

    return MakeLocalResult(
        accepted, rTarget, epsilon_zz, rMaterial, accepted_iterations, false);
}

PlaneStressJ2ElastoPlasticLaw::LocalResult
PlaneStressJ2ElastoPlasticLaw::BracketPlaneStress(
    const PublicVector& rTarget,
    const State& rPrevious,
    const Material& rMaterial)
{
    const double predictor = EpsilonZZPredictor(rTarget, rPrevious, rMaterial);
    const double dx = rTarget[0] - rPrevious.in_plane_strain[0];
    const double dy = rTarget[1] - rPrevious.in_plane_strain[1];
    const double dgamma = rTarget[2] - rPrevious.in_plane_strain[2];
    const double half_width = std::max({
        std::sqrt(dx * dx + dy * dy + 0.5 * dgamma * dgamma),
        std::abs(predictor - rPrevious.epsilon_zz),
        1.0e-10,
    });

    using Point = std::pair<double, Update3D>;
    std::vector<Point> finite_points;
    const auto evaluate = [&](const double EpsilonZZ) -> std::optional<Update3D> {
        try {
            Update3D update = RadialReturn3D(PublicToTensor(rTarget, EpsilonZZ), rPrevious, rMaterial);
            if (!IsFinite(update.state.stress) || !std::isfinite(update.state.stress[2])) {
                return std::nullopt;
            }
            finite_points.emplace_back(EpsilonZZ, update);
            return update;
        } catch (const std::runtime_error&) {
            return std::nullopt;
        }
    };
    const auto is_root = [&](const Update3D& rUpdate) {
        const double scale = std::max({rMaterial.yield_stress, rUpdate.equivalent_stress, 1.0});
        return std::abs(rUpdate.state.stress[2]) / scale <= LocalTolerance;
    };

    if (const auto center = evaluate(predictor); center && is_root(*center)) {
        return MakeLocalResult(*center, rTarget, predictor, rMaterial, 1, true);
    }

    std::optional<std::pair<double, double>> bracket;
    for (int expansion = 0; expansion < MaximumBracketExpansions && !bracket; ++expansion) {
        const double width = std::ldexp(half_width, expansion);
        for (const double candidate : {predictor - width, predictor + width}) {
            if (const auto update = evaluate(candidate); update && is_root(*update)) {
                return MakeLocalResult(*update, rTarget, candidate, rMaterial, expansion + 1, true);
            }
        }
        std::sort(finite_points.begin(), finite_points.end(), [](const Point& rA, const Point& rB) {
            return rA.first < rB.first;
        });
        for (SizeType i = 1; i < finite_points.size(); ++i) {
            const double left_residual = finite_points[i - 1].second.state.stress[2];
            const double right_residual = finite_points[i].second.state.stress[2];
            if (std::signbit(left_residual) != std::signbit(right_residual)) {
                bracket = std::make_pair(finite_points[i - 1].first, finite_points[i].first);
                break;
            }
        }
    }
    if (!bracket) {
        throw std::runtime_error("PLANE_STRESS_BRACKET_NOT_FOUND");
    }

    double left = bracket->first;
    double right = bracket->second;
    const auto left_update = RadialReturn3D(PublicToTensor(rTarget, left), rPrevious, rMaterial);
    double left_residual = left_update.state.stress[2];
    for (int iteration = 1; iteration <= MaximumBracketIterations; ++iteration) {
        const double midpoint = 0.5 * (left + right);
        const auto update = evaluate(midpoint);
        if (!update) {
            throw std::runtime_error("NONFINITE_STATE");
        }
        const double residual = update->state.stress[2];
        if (is_root(*update)) {
            return MakeLocalResult(*update, rTarget, midpoint, rMaterial, iteration, true);
        }
        if (std::signbit(residual) == std::signbit(left_residual)) {
            left = midpoint;
            left_residual = residual;
        } else {
            right = midpoint;
        }
    }
    throw std::runtime_error("PLANE_STRESS_BRACKET_MAX_ITER");
}

PlaneStressJ2ElastoPlasticLaw::LocalResult
PlaneStressJ2ElastoPlasticLaw::SolvePlaneStress(
    const PublicVector& rTarget,
    const State& rPrevious,
    const Material& rMaterial)
{
    try {
        return NewtonPlaneStress(rTarget, rPrevious, rMaterial);
    } catch (const std::runtime_error&) {
        // Restart from the same immutable material state and the same physical
        // predictor. No failed Newton iterate enters the scalar bracket solve.
        return BracketPlaneStress(rTarget, rPrevious, rMaterial);
    }
}

PlaneStressJ2ElastoPlasticLaw::LocalResult
PlaneStressJ2ElastoPlasticLaw::IntegrateSegment(
    const PublicVector& rTarget,
    const State& rPrevious,
    const Material& rMaterial,
    const int Depth)
{
    try {
        return SolvePlaneStress(rTarget, rPrevious, rMaterial);
    } catch (const std::runtime_error& rError) {
        if (Depth >= MaximumLocalSubstepDepth) {
            std::ostringstream message;
            message << "LOCAL_SUBSTEP_DEPTH_EXCEEDED"
                    << " failure_reason=" << rError.what()
                    << " target_in_plane_strain=[" << rTarget[0] << ',' << rTarget[1] << ',' << rTarget[2] << ']'
                    << " epsilon_zz_predictor=" << EpsilonZZPredictor(rTarget, rPrevious, rMaterial)
                    << " alpha=" << rPrevious.alpha
                    << " local_substep_depth=" << Depth;
            throw std::runtime_error(message.str());
        }
        PublicVector midpoint{};
        for (SizeType i = 0; i < midpoint.size(); ++i) {
            midpoint[i] = 0.5 * (rPrevious.in_plane_strain[i] + rTarget[i]);
        }
        LocalResult first = IntegrateSegment(midpoint, rPrevious, rMaterial, Depth + 1);
        LocalResult second = IntegrateSegment(rTarget, first.state, rMaterial, Depth + 1);
        second.local_substep_count += first.local_substep_count;
        second.maximum_substep_depth = std::max({
            Depth + 1,
            first.maximum_substep_depth,
            second.maximum_substep_depth,
        });
        second.plane_stress_iterations = std::max(
            first.plane_stress_iterations,
            second.plane_stress_iterations);
        second.tangent_fallback_used = true;
        second.bracket_fallback_used =
            first.bracket_fallback_used || second.bracket_fallback_used;
        return second;
    }
}

PlaneStressJ2ElastoPlasticLaw::Tangent3
PlaneStressJ2ElastoPlasticLaw::CompleteMappingFiniteDifferenceTangent(
    const PublicVector& rTarget,
    const State& rPrevious,
    const Material& rMaterial)
{
    std::array<PublicVector, 3> columns{};
    for (SizeType column = 0; column < 3; ++column) {
        const double delta = 2.0e-8 * std::max(1.0, std::abs(rTarget[column]));
        PublicVector plus = rTarget;
        PublicVector minus = rTarget;
        plus[column] += delta;
        minus[column] -= delta;
        const LocalResult plus_result = IntegrateSegment(plus, rPrevious, rMaterial, 0);
        const LocalResult minus_result = IntegrateSegment(minus, rPrevious, rMaterial, 0);
        const std::array<SizeType, 3> stress_indices = {{0, 1, 3}};
        for (SizeType row = 0; row < 3; ++row) {
            columns[column][row] =
                (plus_result.state.stress[stress_indices[row]] -
                 minus_result.state.stress[stress_indices[row]]) /
                (2.0 * delta);
        }
    }
    Tangent3 tangent{};
    for (SizeType row = 0; row < 3; ++row) {
        for (SizeType column = 0; column < 3; ++column) {
            tangent[row][column] = columns[column][row];
        }
    }
    return tangent;
}

PlaneStressJ2ElastoPlasticLaw::LocalResult
PlaneStressJ2ElastoPlasticLaw::Integrate(
    const PublicVector& rTarget,
    const State& rPrevious,
    const Material& rMaterial)
{
    LocalResult result = IntegrateSegment(rTarget, rPrevious, rMaterial, 0);
    if (result.tangent_fallback_used) {
        result.tangent = CompleteMappingFiniteDifferenceTangent(rTarget, rPrevious, rMaterial);
    }
    return result;
}

bool PlaneStressJ2ElastoPlasticLaw::SameTarget(
    const PublicVector& rA,
    const PublicVector& rB)
{
    return rA == rB;
}

void PlaneStressJ2ElastoPlasticLaw::CalculateResponse(Parameters& rValues)
{
    const PublicVector target = ReadPublicStrain(rValues);
    const Material material = ReadMaterial(rValues.GetMaterialProperties());
    const auto start = std::chrono::steady_clock::now();
    try {
        mTrialResult = Integrate(target, mCommittedState, material);
    } catch (const std::runtime_error& rError) {
        KRATOS_ERROR
            << "LOCAL_CONSTITUTIVE_INTEGRATION_FAIL"
            << " geometry_id=" << rValues.GetElementGeometry().Id()
            << " integration_point_id=UNAVAILABLE_IN_INNER_LAW_API"
            << " thickness_layer_id=UNAVAILABLE_IN_INNER_LAW_API"
            << " structural_role=UNAVAILABLE_IN_INNER_LAW_API"
            << " target_in_plane_strain=[" << target[0] << ',' << target[1] << ',' << target[2] << ']'
            << " failure_reason=" << rError.what() << std::endl;
    }
    const auto stop = std::chrono::steady_clock::now();
    mMaterialIntegrationWallTime += std::chrono::duration<double>(stop - start).count();
    ++mTotalConstitutiveCalls;
    const double alpha_guard = 64.0 * std::numeric_limits<double>::epsilon() *
        std::max(std::abs(mCommittedState.alpha), 1.0);
    if (mTrialResult.state.alpha > mCommittedState.alpha + alpha_guard) {
        ++mTotalPlasticCalls;
    } else {
        ++mTotalElasticCalls;
    }
    if (mTrialResult.local_substep_count > 1) {
        ++mTotalLocallySubsteppedCalls;
    }
    mTotalLocalSubsteps += mTrialResult.local_substep_count;
    mMaximumSubstepDepth = std::max(mMaximumSubstepDepth, mTrialResult.maximum_substep_depth);
    mMaximumPlaneStressIterations = std::max(
        mMaximumPlaneStressIterations,
        mTrialResult.plane_stress_iterations);
    mTotalTangentFallbackCalls += mTrialResult.tangent_fallback_used ? 1 : 0;
    mTotalBracketFallbackCalls += mTrialResult.bracket_fallback_used ? 1 : 0;
    mTrialIsValid = true;

    auto& r_options = rValues.GetOptions();
    if (r_options.Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        auto& r_stress = rValues.GetStressVector();
        if (r_stress.size() != 3) {
            r_stress.resize(3, false);
        }
        r_stress[0] = mTrialResult.state.stress[0];
        r_stress[1] = mTrialResult.state.stress[1];
        r_stress[2] = mTrialResult.state.stress[3];
    }
    if (r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) {
        auto& r_tangent = rValues.GetConstitutiveMatrix();
        if (r_tangent.size1() != 3 || r_tangent.size2() != 3) {
            r_tangent.resize(3, 3, false);
        }
        for (SizeType row = 0; row < 3; ++row) {
            for (SizeType column = 0; column < 3; ++column) {
                r_tangent(row, column) = mTrialResult.tangent[row][column];
            }
        }
    }
}

void PlaneStressJ2ElastoPlasticLaw::FinalizeResponse(Parameters& rValues)
{
    const PublicVector target = ReadPublicStrain(rValues);
    if (!mTrialIsValid || !SameTarget(mTrialResult.state.in_plane_strain, target)) {
        CalculateResponse(rValues);
    }
    mCommittedState = mTrialResult.state;
}

void PlaneStressJ2ElastoPlasticLaw::CalculateMaterialResponsePK1(Parameters& rValues)
{
    CalculateResponse(rValues);
}

void PlaneStressJ2ElastoPlasticLaw::CalculateMaterialResponsePK2(Parameters& rValues)
{
    CalculateResponse(rValues);
}

void PlaneStressJ2ElastoPlasticLaw::CalculateMaterialResponseKirchhoff(Parameters& rValues)
{
    CalculateResponse(rValues);
}

void PlaneStressJ2ElastoPlasticLaw::CalculateMaterialResponseCauchy(Parameters& rValues)
{
    CalculateResponse(rValues);
}

void PlaneStressJ2ElastoPlasticLaw::FinalizeMaterialResponsePK1(Parameters& rValues)
{
    FinalizeResponse(rValues);
}

void PlaneStressJ2ElastoPlasticLaw::FinalizeMaterialResponsePK2(Parameters& rValues)
{
    FinalizeResponse(rValues);
}

void PlaneStressJ2ElastoPlasticLaw::FinalizeMaterialResponseKirchhoff(Parameters& rValues)
{
    FinalizeResponse(rValues);
}

void PlaneStressJ2ElastoPlasticLaw::FinalizeMaterialResponseCauchy(Parameters& rValues)
{
    FinalizeResponse(rValues);
}

bool PlaneStressJ2ElastoPlasticLaw::Has(const Variable<double>& rThisVariable)
{
    return rThisVariable == VON_MISES_STRESS ||
        rThisVariable == EQUIVALENT_PLASTIC_STRAIN ||
        rThisVariable == ACCUMULATED_PLASTIC_STRAIN ||
        rThisVariable == PLASTIC_DISSIPATION ||
        rThisVariable == SHELL_CL_EQUIVALENT_PLASTIC_STRAIN ||
        rThisVariable == SHELL_CL_PLASTIC_DISSIPATION ||
        rThisVariable == SHELL_CL_PLANE_STRESS_RESIDUAL ||
        rThisVariable == SHELL_CL_YIELD_RESIDUAL ||
        rThisVariable == SHELL_CL_MATERIAL_INTEGRATION_WALL_TIME;
}

bool PlaneStressJ2ElastoPlasticLaw::Has(const Variable<int>& rThisVariable)
{
    return rThisVariable == SHELL_CL_LOCAL_SUBSTEP_COUNT ||
        rThisVariable == SHELL_CL_LOCAL_SUBSTEP_DEPTH ||
        rThisVariable == SHELL_CL_LOCAL_RETURN_ITERATIONS ||
        rThisVariable == SHELL_CL_TANGENT_FALLBACK_USED ||
        rThisVariable == SHELL_CL_PLANE_STRESS_BRACKET_FALLBACK_USED ||
        rThisVariable == SHELL_CL_TOTAL_CONSTITUTIVE_CALLS ||
        rThisVariable == SHELL_CL_TOTAL_ELASTIC_CALLS ||
        rThisVariable == SHELL_CL_TOTAL_PLASTIC_CALLS ||
        rThisVariable == SHELL_CL_TOTAL_LOCALLY_SUBSTEPPED_CALLS ||
        rThisVariable == SHELL_CL_TOTAL_LOCAL_SUBSTEPS ||
        rThisVariable == SHELL_CL_MAXIMUM_SUBSTEP_DEPTH ||
        rThisVariable == SHELL_CL_MAXIMUM_PLANE_STRESS_ITERATIONS ||
        rThisVariable == SHELL_CL_TOTAL_TANGENT_FALLBACK_CALLS ||
        rThisVariable == SHELL_CL_TOTAL_BRACKET_FALLBACK_CALLS;
}

bool PlaneStressJ2ElastoPlasticLaw::Has(const Variable<Vector>& rThisVariable)
{
    return rThisVariable == PLASTIC_STRAIN_VECTOR ||
        rThisVariable == SHELL_CL_PLASTIC_STRAIN_VECTOR;
}

const PlaneStressJ2ElastoPlasticLaw::LocalResult&
PlaneStressJ2ElastoPlasticLaw::CurrentResult() const
{
    return mTrialResult;
}

double& PlaneStressJ2ElastoPlasticLaw::GetValue(
    const Variable<double>& rThisVariable,
    double& rValue)
{
    const auto& r_result = CurrentResult();
    if (rThisVariable == VON_MISES_STRESS) {
        rValue = r_result.equivalent_stress;
    } else if (
        rThisVariable == EQUIVALENT_PLASTIC_STRAIN ||
        rThisVariable == ACCUMULATED_PLASTIC_STRAIN ||
        rThisVariable == SHELL_CL_EQUIVALENT_PLASTIC_STRAIN) {
        rValue = r_result.state.alpha;
    } else if (
        rThisVariable == PLASTIC_DISSIPATION ||
        rThisVariable == SHELL_CL_PLASTIC_DISSIPATION) {
        rValue = r_result.state.plastic_dissipation;
    } else if (rThisVariable == SHELL_CL_PLANE_STRESS_RESIDUAL) {
        rValue = r_result.plane_stress_residual;
    } else if (rThisVariable == SHELL_CL_YIELD_RESIDUAL) {
        rValue = r_result.yield_residual;
    } else if (rThisVariable == SHELL_CL_MATERIAL_INTEGRATION_WALL_TIME) {
        rValue = mMaterialIntegrationWallTime;
    }
    return rValue;
}

int& PlaneStressJ2ElastoPlasticLaw::GetValue(
    const Variable<int>& rThisVariable,
    int& rValue)
{
    const auto& r_result = CurrentResult();
    if (rThisVariable == SHELL_CL_LOCAL_SUBSTEP_COUNT) {
        rValue = r_result.local_substep_count;
    } else if (rThisVariable == SHELL_CL_LOCAL_SUBSTEP_DEPTH) {
        rValue = r_result.maximum_substep_depth;
    } else if (rThisVariable == SHELL_CL_LOCAL_RETURN_ITERATIONS) {
        rValue = r_result.plane_stress_iterations;
    } else if (rThisVariable == SHELL_CL_TANGENT_FALLBACK_USED) {
        rValue = r_result.tangent_fallback_used ? 1 : 0;
    } else if (rThisVariable == SHELL_CL_PLANE_STRESS_BRACKET_FALLBACK_USED) {
        rValue = r_result.bracket_fallback_used ? 1 : 0;
    } else if (rThisVariable == SHELL_CL_TOTAL_CONSTITUTIVE_CALLS) {
        rValue = mTotalConstitutiveCalls;
    } else if (rThisVariable == SHELL_CL_TOTAL_ELASTIC_CALLS) {
        rValue = mTotalElasticCalls;
    } else if (rThisVariable == SHELL_CL_TOTAL_PLASTIC_CALLS) {
        rValue = mTotalPlasticCalls;
    } else if (rThisVariable == SHELL_CL_TOTAL_LOCALLY_SUBSTEPPED_CALLS) {
        rValue = mTotalLocallySubsteppedCalls;
    } else if (rThisVariable == SHELL_CL_TOTAL_LOCAL_SUBSTEPS) {
        rValue = mTotalLocalSubsteps;
    } else if (rThisVariable == SHELL_CL_MAXIMUM_SUBSTEP_DEPTH) {
        rValue = mMaximumSubstepDepth;
    } else if (rThisVariable == SHELL_CL_MAXIMUM_PLANE_STRESS_ITERATIONS) {
        rValue = mMaximumPlaneStressIterations;
    } else if (rThisVariable == SHELL_CL_TOTAL_TANGENT_FALLBACK_CALLS) {
        rValue = mTotalTangentFallbackCalls;
    } else if (rThisVariable == SHELL_CL_TOTAL_BRACKET_FALLBACK_CALLS) {
        rValue = mTotalBracketFallbackCalls;
    }
    return rValue;
}

Vector& PlaneStressJ2ElastoPlasticLaw::GetValue(
    const Variable<Vector>& rThisVariable,
    Vector& rValue)
{
    const auto& r_plastic_strain = CurrentResult().state.plastic_strain;
    if (rThisVariable == PLASTIC_STRAIN_VECTOR) {
        // Standard Kratos plane-stress convention expected by the shell
        // ThicknessIntegratedIsotropicConstitutiveLaw output adapters:
        // [eps_p_xx, eps_p_yy, gamma_p_xy].  Keep the six-component
        // SHELL_CL_* observable below unchanged for existing diagnostics.
        if (rValue.size() != 3) {
            rValue.resize(3, false);
        }
        rValue[0] = r_plastic_strain[0];
        rValue[1] = r_plastic_strain[1];
        rValue[2] = 2.0 * r_plastic_strain[3];
    } else if (rThisVariable == SHELL_CL_PLASTIC_STRAIN_VECTOR) {
        if (rValue.size() != 6) {
            rValue.resize(6, false);
        }
        for (SizeType i = 0; i < 6; ++i) {
            rValue[i] = r_plastic_strain[i];
        }
    }
    return rValue;
}

double& PlaneStressJ2ElastoPlasticLaw::CalculateValue(
    Parameters& rParameters,
    const Variable<double>& rThisVariable,
    double& rValue)
{
    if (Has(rThisVariable)) {
        const PublicVector target = ReadPublicStrain(rParameters);
        if (!mTrialIsValid || !SameTarget(mTrialResult.state.in_plane_strain, target)) {
            CalculateResponse(rParameters);
        }
        return GetValue(rThisVariable, rValue);
    }
    return BaseType::CalculateValue(rParameters, rThisVariable, rValue);
}

Vector& PlaneStressJ2ElastoPlasticLaw::CalculateValue(
    Parameters& rParameters,
    const Variable<Vector>& rThisVariable,
    Vector& rValue)
{
    if (Has(rThisVariable)) {
        const PublicVector target = ReadPublicStrain(rParameters);
        if (!mTrialIsValid || !SameTarget(mTrialResult.state.in_plane_strain, target)) {
            CalculateResponse(rParameters);
        }
        return GetValue(rThisVariable, rValue);
    }
    return BaseType::CalculateValue(rParameters, rThisVariable, rValue);
}

int PlaneStressJ2ElastoPlasticLaw::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    (void)rElementGeometry;
    (void)rCurrentProcessInfo;
    ReadMaterial(rMaterialProperties);
    return 0;
}

void PlaneStressJ2ElastoPlasticLaw::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    for (SizeType i = 0; i < 6; ++i) {
        rSerializer.save("CommittedPlasticStrain" + std::to_string(i), mCommittedState.plastic_strain[i]);
        rSerializer.save("CommittedStress" + std::to_string(i), mCommittedState.stress[i]);
    }
    for (SizeType i = 0; i < 3; ++i) {
        rSerializer.save("CommittedInPlaneStrain" + std::to_string(i), mCommittedState.in_plane_strain[i]);
    }
    rSerializer.save("CommittedAlpha", mCommittedState.alpha);
    rSerializer.save("CommittedEpsilonZZ", mCommittedState.epsilon_zz);
    rSerializer.save("CommittedPlasticDissipation", mCommittedState.plastic_dissipation);
    rSerializer.save("TotalConstitutiveCalls", mTotalConstitutiveCalls);
    rSerializer.save("TotalElasticCalls", mTotalElasticCalls);
    rSerializer.save("TotalPlasticCalls", mTotalPlasticCalls);
    rSerializer.save("TotalLocallySubsteppedCalls", mTotalLocallySubsteppedCalls);
    rSerializer.save("TotalLocalSubsteps", mTotalLocalSubsteps);
    rSerializer.save("MaximumSubstepDepth", mMaximumSubstepDepth);
    rSerializer.save("MaximumPlaneStressIterations", mMaximumPlaneStressIterations);
    rSerializer.save("TotalTangentFallbackCalls", mTotalTangentFallbackCalls);
    rSerializer.save("TotalBracketFallbackCalls", mTotalBracketFallbackCalls);
    rSerializer.save("MaterialIntegrationWallTime", mMaterialIntegrationWallTime);
}

void PlaneStressJ2ElastoPlasticLaw::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    for (SizeType i = 0; i < 6; ++i) {
        rSerializer.load("CommittedPlasticStrain" + std::to_string(i), mCommittedState.plastic_strain[i]);
        rSerializer.load("CommittedStress" + std::to_string(i), mCommittedState.stress[i]);
    }
    for (SizeType i = 0; i < 3; ++i) {
        rSerializer.load("CommittedInPlaneStrain" + std::to_string(i), mCommittedState.in_plane_strain[i]);
    }
    rSerializer.load("CommittedAlpha", mCommittedState.alpha);
    rSerializer.load("CommittedEpsilonZZ", mCommittedState.epsilon_zz);
    rSerializer.load("CommittedPlasticDissipation", mCommittedState.plastic_dissipation);
    rSerializer.load("TotalConstitutiveCalls", mTotalConstitutiveCalls);
    rSerializer.load("TotalElasticCalls", mTotalElasticCalls);
    rSerializer.load("TotalPlasticCalls", mTotalPlasticCalls);
    rSerializer.load("TotalLocallySubsteppedCalls", mTotalLocallySubsteppedCalls);
    rSerializer.load("TotalLocalSubsteps", mTotalLocalSubsteps);
    rSerializer.load("MaximumSubstepDepth", mMaximumSubstepDepth);
    rSerializer.load("MaximumPlaneStressIterations", mMaximumPlaneStressIterations);
    rSerializer.load("TotalTangentFallbackCalls", mTotalTangentFallbackCalls);
    rSerializer.load("TotalBracketFallbackCalls", mTotalBracketFallbackCalls);
    rSerializer.load("MaterialIntegrationWallTime", mMaterialIntegrationWallTime);
    mTrialResult = LocalResult{};
    mTrialResult.state = mCommittedState;
    mTrialResult.equivalent_stress = VonMises(mCommittedState.stress);
    mTrialIsValid = false;
}

} // namespace Kratos
