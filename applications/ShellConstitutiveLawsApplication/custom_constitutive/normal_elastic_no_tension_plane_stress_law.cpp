#include "custom_constitutive/normal_elastic_no_tension_plane_stress_law.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "includes/variables.h"

namespace Kratos
{

ConstitutiveLaw::Pointer NormalElasticNoTensionPlaneStressLaw::Clone() const
{
    return Kratos::make_shared<NormalElasticNoTensionPlaneStressLaw>(*this);
}

NormalElasticNoTensionPlaneStressLaw::Tensor2 NormalElasticNoTensionPlaneStressLaw::Add(
    const Tensor2& rA,
    const Tensor2& rB)
{
    return Tensor2{rA.xx + rB.xx, rA.yy + rB.yy, rA.xy + rB.xy};
}

NormalElasticNoTensionPlaneStressLaw::Tensor2 NormalElasticNoTensionPlaneStressLaw::Scale(
    const double Factor,
    const Tensor2& rA)
{
    return Tensor2{Factor * rA.xx, Factor * rA.yy, Factor * rA.xy};
}

double NormalElasticNoTensionPlaneStressLaw::DoubleContract(
    const Tensor2& rA,
    const Tensor2& rB)
{
    return rA.xx * rB.xx + rA.yy * rB.yy + 2.0 * rA.xy * rB.xy;
}

NormalElasticNoTensionPlaneStressLaw::SpectralState NormalElasticNoTensionPlaneStressLaw::EvaluateSpectralState(
    const ConstitutiveLaw::StrainVectorType& rStrainVector,
    const double YoungsModulus,
    const double PoissonRatio)
{
    KRATOS_ERROR_IF(rStrainVector.size() != 3)
        << "NormalElasticNoTensionPlaneStressLaw requires strain size 3, got "
        << rStrainVector.size() << std::endl;

    const double exx = rStrainVector[0];
    const double eyy = rStrainVector[1];
    const double gamma_xy = rStrainVector[2];
    const double mean = 0.5 * (exx + eyy);
    const double difference = 0.5 * (exx - eyy);
    const double half_shear = 0.5 * gamma_xy;
    const double radius = std::hypot(difference, half_shear);

    SpectralState state;
    state.e1 = mean - radius;
    state.e2 = mean + radius;

    if (radius == 0.0) {
        // Repeated principal strains are never in the interior of Branch U.
        // Freeze a deterministic projector for diagnostics only.
        state.p1 = Tensor2{1.0, 0.0, 0.0};
    } else if (half_shear == 0.0) {
        // On an exactly axis-aligned state the spectral projectors are known
        // analytically. Preserve exact zeros/ones instead of introducing
        // round-off through the quotient representation.
        state.p1 = exx <= eyy ? Tensor2{1.0, 0.0, 0.0} : Tensor2{0.0, 1.0, 0.0};
    } else {
        const double denominator = state.e1 - state.e2;
        state.p1 = Tensor2{
            (exx - state.e2) / denominator,
            (eyy - state.e2) / denominator,
            half_shear / denominator,
        };
    }
    state.p2 = Tensor2{1.0 - state.p1.xx, 1.0 - state.p1.yy, -state.p1.xy};

    const double c = YoungsModulus / (1.0 - PoissonRatio * PoissonRatio);
    state.s1_trial = c * (state.e1 + PoissonRatio * state.e2);
    state.s2_trial = c * (state.e2 + PoissonRatio * state.e1);

    // Boundary convention: e1 == 0 is slack.  Away from the
    // origin, the C/U boundary remains s2_trial == 0 -> compression.
    if (state.e1 >= 0.0) {
        state.branch = Branch::Slack;
    } else if (state.s2_trial <= 0.0) {
        state.branch = Branch::Compression;
    } else if (state.e1 < 0.0) {
        // Explicitly retain compression on the open branch until the slack
        // boundary e1 == 0 is reached.
        state.branch = Branch::Open;
    } else {
        KRATOS_ERROR << "NormalElasticNoTensionPlaneStressLaw reached an unreachable branch state." << std::endl;
    }
    return state;
}

NormalElasticNoTensionPlaneStressLaw::Tensor2 NormalElasticNoTensionPlaneStressLaw::OpenTangentAction(
    const SpectralState& rState,
    const Tensor2& rPerturbation,
    const double YoungsModulus)
{
    const double denominator = rState.e1 - rState.e2;
    const double scale = std::max(std::abs(rState.e1), std::abs(rState.e2));
    const double guard = 16.0 * std::numeric_limits<double>::epsilon() * scale;
    KRATOS_ERROR_IF(scale == 0.0 || std::abs(denominator) <= guard)
        << "NormalElasticNoTensionPlaneStressLaw open branch reached a repeated/ill-conditioned principal-strain state."
        << std::endl;

    const Tensor2 eigenvalue_part = Scale(DoubleContract(rState.p1, rPerturbation), rState.p1);

    // dP1 = (P2 dE P1 + P1 dE P2)/(e1-e2).  Compute the
    // symmetric sum explicitly rather than relying on eigenvector signs.
    const auto product = [](const Tensor2& rA, const Tensor2& rB) -> std::array<double, 4> {
        return {
            rA.xx * rB.xx + rA.xy * rB.xy,
            rA.xx * rB.xy + rA.xy * rB.yy,
            rA.xy * rB.xx + rA.yy * rB.xy,
            rA.xy * rB.xy + rA.yy * rB.yy,
        };
    };
    const auto product_general_symmetric = [&](const Tensor2& rA, const Tensor2& rB, const Tensor2& rC) {
        const auto ab = product(rA, rB);
        return std::array<double, 4>{
            ab[0] * rC.xx + ab[1] * rC.xy,
            ab[0] * rC.xy + ab[1] * rC.yy,
            ab[2] * rC.xx + ab[3] * rC.xy,
            ab[2] * rC.xy + ab[3] * rC.yy,
        };
    };

    const auto p2_dp1 = product_general_symmetric(rState.p2, rPerturbation, rState.p1);
    const auto p1_dp2 = product_general_symmetric(rState.p1, rPerturbation, rState.p2);
    const Tensor2 rotation_part{
        p2_dp1[0] + p1_dp2[0],
        p2_dp1[3] + p1_dp2[3],
        0.5 * (p2_dp1[1] + p1_dp2[1] + p2_dp1[2] + p1_dp2[2]),
    };

    return Scale(
        YoungsModulus,
        Add(eigenvalue_part, Scale(rState.e1 / denominator, rotation_part)));
}

void NormalElasticNoTensionPlaneStressLaw::CalculatePK2Stress(
    const ConstitutiveLaw::StrainVectorType& rStrainVector,
    ConstitutiveLaw::StressVectorType& rStressVector,
    ConstitutiveLaw::Parameters& rValues)
{
    const Properties& r_properties = rValues.GetMaterialProperties();
    const double youngs_modulus = r_properties[YOUNG_MODULUS];
    const double poisson_ratio = r_properties[POISSON_RATIO];
    const SpectralState state = EvaluateSpectralState(rStrainVector, youngs_modulus, poisson_ratio);

    if (rStressVector.size() != 3) {
        rStressVector.resize(3, false);
    }

    if (state.branch == Branch::Compression) {
        BaseType::CalculatePK2Stress(rStrainVector, rStressVector, rValues);
        return;
    }

    if (state.branch == Branch::Open) {
        const Tensor2 sigma = Scale(youngs_modulus * state.e1, state.p1);
        rStressVector[0] = sigma.xx;
        rStressVector[1] = sigma.yy;
        rStressVector[2] = sigma.xy;
        return;
    }

    rStressVector[0] = 0.0;
    rStressVector[1] = 0.0;
    rStressVector[2] = 0.0;
}

void NormalElasticNoTensionPlaneStressLaw::CalculateElasticMatrix(
    ConstitutiveLaw::VoigtSizeMatrixType& rConstitutiveMatrix,
    ConstitutiveLaw::Parameters& rValues)
{
    const Properties& r_properties = rValues.GetMaterialProperties();
    const double youngs_modulus = r_properties[YOUNG_MODULUS];
    const double poisson_ratio = r_properties[POISSON_RATIO];
    const ConstitutiveLaw::StrainVectorType& r_strain_vector = rValues.GetStrainVector();
    const SpectralState state = EvaluateSpectralState(r_strain_vector, youngs_modulus, poisson_ratio);

    if (state.branch == Branch::Compression) {
        BaseType::CalculateElasticMatrix(rConstitutiveMatrix, rValues);
        return;
    }

    if (rConstitutiveMatrix.size1() != 3 || rConstitutiveMatrix.size2() != 3) {
        rConstitutiveMatrix.resize(3, 3, false);
    }
    rConstitutiveMatrix.clear();

    if (state.branch == Branch::Slack) {
        return;
    }

    const std::array<Tensor2, 3> engineering_basis = {
        Tensor2{1.0, 0.0, 0.0},
        Tensor2{0.0, 1.0, 0.0},
        Tensor2{0.0, 0.0, 0.5},
    };

    for (SizeType column = 0; column < engineering_basis.size(); ++column) {
        const Tensor2 d_sigma = OpenTangentAction(state, engineering_basis[column], youngs_modulus);
        rConstitutiveMatrix(0, column) = d_sigma.xx;
        rConstitutiveMatrix(1, column) = d_sigma.yy;
        rConstitutiveMatrix(2, column) = d_sigma.xy;
    }
}

} // namespace Kratos
