#include "custom_constitutive/plane_stress_j2_projected_law.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "constitutive_laws_application_variables.h"
#include "shell_constitutive_laws_application_variables.h"
#include "includes/variables.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{
namespace
{
constexpr double YieldRelativeTolerance = 1.0e-12;
constexpr double RootRelativeTolerance = 1.0e-12;
constexpr int MaxLocalIterations = 16;
}

PlaneStressJ2ProjectedLaw::PlaneStressJ2ProjectedLaw()
    : LinearPlaneStress()
{
    ResetState();
}

ConstitutiveLaw::Pointer PlaneStressJ2ProjectedLaw::Clone() const
{
    return Kratos::make_shared<PlaneStressJ2ProjectedLaw>(*this);
}

void PlaneStressJ2ProjectedLaw::ResetState()
{
    mCommittedStrain = ZeroVector(3);
    mCommittedStress = ZeroVector(3);
    mTrialStress = ZeroVector(3);
    mTrialStressIsValid = false;
    mCommittedPlasticStrainTensor = ZeroVector(4);
    mEquivalentPlasticStrain = 0.0;
    mPlasticDissipation = 0.0;
}

void PlaneStressJ2ProjectedLaw::InitializeMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    (void)rMaterialProperties;
    (void)rElementGeometry;
    (void)rShapeFunctionsValues;
    ResetState();
}

PlaneStressJ2ProjectedLaw::Matrix3 PlaneStressJ2ProjectedLaw::ElasticMatrix(
    const double E,
    const double Nu)
{
    const double c = E / (1.0 - Nu * Nu);
    const double G = E / (2.0 * (1.0 + Nu));
    return {{{c, c * Nu, 0.0}, {c * Nu, c, 0.0}, {0.0, 0.0, G}}};
}

double PlaneStressJ2ProjectedLaw::PlaneStressVonMises(const Array3& rStress)
{
    const double sx = rStress[0];
    const double sy = rStress[1];
    const double txy = rStress[2];
    const double q2 = sx * sx - sx * sy + sy * sy + 3.0 * txy * txy;
    return std::sqrt(std::max(q2, 0.0));
}

PlaneStressJ2ProjectedLaw::Array3 PlaneStressJ2ProjectedLaw::Modal(const Array3& rStress)
{
    return {0.5 * (rStress[0] + rStress[1]), 0.5 * (rStress[0] - rStress[1]), rStress[2]};
}

PlaneStressJ2ProjectedLaw::Array3 PlaneStressJ2ProjectedLaw::FromModal(const Array3& rModal)
{
    return {rModal[0] + rModal[1], rModal[0] - rModal[1], rModal[2]};
}

bool PlaneStressJ2ProjectedLaw::IsFinite(const Array3& rValues)
{
    return std::all_of(rValues.begin(), rValues.end(), [](const double Value) { return std::isfinite(Value); });
}

bool PlaneStressJ2ProjectedLaw::IsFinite(const Matrix3& rValues)
{
    return std::all_of(rValues.begin(), rValues.end(), [](const Array3& rRow) { return IsFinite(rRow); });
}

PlaneStressJ2ProjectedLaw::IntegrationResult PlaneStressJ2ProjectedLaw::Integrate(
    const ConstitutiveLaw::StrainVectorType& rTargetStrain,
    const Properties& rProperties) const
{
    KRATOS_ERROR_IF(rTargetStrain.size() != 3)
        << "PlaneStressJ2ProjectedLaw requires strain size 3, got "
        << rTargetStrain.size() << std::endl;
    KRATOS_ERROR_IF(mCommittedStrain.size() != 3 || mCommittedStress.size() != 3 || mCommittedPlasticStrainTensor.size() != 4)
        << "PlaneStressJ2ProjectedLaw internal state has invalid dimensions." << std::endl;

    const double E = rProperties[YOUNG_MODULUS];
    const double nu = rProperties[POISSON_RATIO];
    const double fy = rProperties[YIELD_STRESS];
    KRATOS_ERROR_IF_NOT(std::isfinite(E) && E > 0.0) << "YOUNG_MODULUS must be positive and finite." << std::endl;
    KRATOS_ERROR_IF_NOT(std::isfinite(nu) && nu > -1.0 && nu < 0.5) << "POISSON_RATIO must satisfy -1 < nu < 0.5." << std::endl;
    KRATOS_ERROR_IF_NOT(std::isfinite(fy) && fy > 0.0) << "YIELD_STRESS must be positive and finite." << std::endl;

    const Matrix3 De = ElasticMatrix(E, nu);
    Array3 trial{0.0, 0.0, 0.0};
    for (SizeType i = 0; i < 3; ++i) {
        trial[i] = mCommittedStress[i];
        for (SizeType j = 0; j < 3; ++j) {
            trial[i] += De[i][j] * (rTargetStrain[j] - mCommittedStrain[j]);
        }
    }
    KRATOS_ERROR_IF_NOT(IsFinite(trial)) << "Projected J2 elastic predictor is non-finite." << std::endl;

    IntegrationResult result;
    result.stress = trial;
    result.tangent = De;
    for (SizeType i = 0; i < 4; ++i) {
        result.plastic_strain_tensor[i] = mCommittedPlasticStrainTensor[i];
    }
    result.alpha = mEquivalentPlasticStrain;
    result.plastic_dissipation = mPlasticDissipation;
    result.q_trial = PlaneStressVonMises(trial);
    result.q_final = result.q_trial;

    if (result.q_trial <= fy * (1.0 + YieldRelativeTolerance)) {
        return result;
    }

    result.elastic = false;
    const Array3 trial_modal = Modal(trial);
    const double mt = trial_modal[0];
    const double dt = trial_modal[1];
    const double tt = trial_modal[2];
    const double G = E / (2.0 * (1.0 + nu));
    const double a = E / (3.0 * (1.0 - nu));
    const double b = 2.0 * G;
    KRATOS_ERROR_IF_NOT(a > 0.0 && b > a)
        << "Projected J2 expected 0 < a < b in the physical isotropic range." << std::endl;

    const double A = mt * mt;
    const double B = 3.0 * (dt * dt + tt * tt);
    const auto residual = [=](const double Kappa) {
        const double da = 1.0 + a * Kappa;
        const double db = 1.0 + b * Kappa;
        return A / (da * da) + B / (db * db) - fy * fy;
    };
    const auto derivative = [=](const double Kappa) {
        const double da = 1.0 + a * Kappa;
        const double db = 1.0 + b * Kappa;
        return -2.0 * a * A / (da * da * da) - 2.0 * b * B / (db * db * db);
    };

    const double kappa_lower = (result.q_trial / fy - 1.0) / b;
    const double kappa_upper = (result.q_trial / fy - 1.0) / a;
    const double residual_scale = std::max(fy * fy, 1.0);
    const double interval_guard = 128.0 * std::numeric_limits<double>::epsilon() * residual_scale;
    KRATOS_ERROR_IF(kappa_lower < 0.0 || kappa_upper < kappa_lower)
        << "Projected J2 analytic consistency interval is invalid." << std::endl;
    KRATOS_ERROR_IF(residual(kappa_lower) < -interval_guard || residual(kappa_upper) > interval_guard)
        << "Projected J2 analytic consistency bounds were violated." << std::endl;

    double kappa = kappa_lower;
    int iterations = 0;
    for (; iterations <= MaxLocalIterations; ++iterations) {
        const double f = residual(kappa);
        if (std::abs(f) <= RootRelativeTolerance * residual_scale) {
            break;
        }
        KRATOS_ERROR_IF(iterations == MaxLocalIterations)
            << "PlaneStressJ2ProjectedLaw scalar consistency Newton did not converge in "
            << MaxLocalIterations << " iterations. residual=" << f << std::endl;
        const double df = derivative(kappa);
        KRATOS_ERROR_IF_NOT(std::isfinite(df) && df < 0.0)
            << "Projected J2 scalar consistency derivative is invalid." << std::endl;
        const double candidate = kappa - f / df;
        KRATOS_ERROR_IF_NOT(std::isfinite(candidate))
            << "Projected J2 scalar consistency produced a non-finite iterate." << std::endl;
        const double monotone_guard = 256.0 * std::numeric_limits<double>::epsilon()
            * std::max({std::abs(kappa), std::abs(candidate), 1.0});
        KRATOS_ERROR_IF(candidate + monotone_guard < kappa || candidate > kappa_upper + monotone_guard)
            << "Projected J2 Newton violated its proven monotone interval. "
            << "kappa=" << kappa << " candidate=" << candidate << " upper=" << kappa_upper << std::endl;
        kappa = candidate;
    }

    result.kappa = kappa;
    result.iterations = iterations;
    const double rm = 1.0 / (1.0 + a * kappa);
    const double rb = 1.0 / (1.0 + b * kappa);
    const Array3 final_modal{mt * rm, dt * rb, tt * rb};
    result.stress = FromModal(final_modal);
    result.q_final = PlaneStressVonMises(result.stress);

    const double m = final_modal[0];
    const double d = final_modal[1];
    const double t = final_modal[2];
    result.plastic_strain_tensor[0] += kappa * (m / 3.0 + d);
    result.plastic_strain_tensor[1] += kappa * (m / 3.0 - d);
    result.plastic_strain_tensor[2] += -2.0 * kappa * m / 3.0;
    result.plastic_strain_tensor[3] += kappa * t;
    const double delta_alpha = (2.0 / 3.0) * fy * kappa;
    result.alpha += delta_alpha;
    result.plastic_dissipation += fy * delta_alpha;

    // Analytical consistent tangent of the complete committed-state map:
    //   y = R y_trial,
    //   dy/dy_trial = R - h (n^T R)/(n^T h),
    //   C_alg = T^-1 (dy/dy_trial) T D_e.
    const Array3 n{m, 3.0 * d, 3.0 * t};
    const Array3 h{
        -a * m / (1.0 + a * kappa),
        -b * d / (1.0 + b * kappa),
        -b * t / (1.0 + b * kappa),
    };
    const double denominator = n[0] * h[0] + n[1] * h[1] + n[2] * h[2];
    KRATOS_ERROR_IF_NOT(std::isfinite(denominator) && denominator < 0.0)
        << "Projected J2 tangent encountered invalid KKT denominator." << std::endl;

    const Matrix3 T{{{0.5, 0.5, 0.0}, {0.5, -0.5, 0.0}, {0.0, 0.0, 1.0}}};
    const Matrix3 Ti{{{1.0, 1.0, 0.0}, {1.0, -1.0, 0.0}, {0.0, 0.0, 1.0}}};
    const Array3 rdiag{rm, rb, rb};
    Matrix3 modal_jacobian{{{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}};
    for (SizeType i = 0; i < 3; ++i) {
        for (SizeType j = 0; j < 3; ++j) {
            const double Rij = i == j ? rdiag[i] : 0.0;
            const double nRj = n[j] * rdiag[j];
            modal_jacobian[i][j] = Rij - h[i] * nRj / denominator;
        }
    }

    Matrix3 temp1{{{0.0,0.0,0.0},{0.0,0.0,0.0},{0.0,0.0,0.0}}};
    Matrix3 temp2 = temp1;
    Matrix3 temp3 = temp1;
    for (SizeType i = 0; i < 3; ++i) {
        for (SizeType j = 0; j < 3; ++j) {
            for (SizeType k = 0; k < 3; ++k) {
                temp1[i][j] += Ti[i][k] * modal_jacobian[k][j];
            }
        }
    }
    for (SizeType i = 0; i < 3; ++i) {
        for (SizeType j = 0; j < 3; ++j) {
            for (SizeType k = 0; k < 3; ++k) {
                temp2[i][j] += temp1[i][k] * T[k][j];
            }
        }
    }
    for (SizeType i = 0; i < 3; ++i) {
        for (SizeType j = 0; j < 3; ++j) {
            for (SizeType k = 0; k < 3; ++k) {
                temp3[i][j] += temp2[i][k] * De[k][j];
            }
        }
    }
    result.tangent = temp3;

    KRATOS_ERROR_IF_NOT(IsFinite(result.stress) && IsFinite(result.tangent))
        << "Projected J2 return produced non-finite stress or tangent." << std::endl;
    const double yield_residual = std::abs(result.q_final - fy);
    KRATOS_ERROR_IF(yield_residual > 1.0e-9 * std::max(fy, 1.0))
        << "Projected J2 return failed yield consistency: q=" << result.q_final
        << " fy=" << fy << std::endl;
    const double incompressibility = result.plastic_strain_tensor[0]
        + result.plastic_strain_tensor[1] + result.plastic_strain_tensor[2];
    KRATOS_ERROR_IF(std::abs(incompressibility) > 1.0e-11)
        << "Projected J2 accumulated plastic strain lost incompressibility: trace="
        << incompressibility << std::endl;

    return result;
}

void PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2(
    ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY;

    const Flags& r_options = rValues.GetOptions();
    if (!r_options.Is(ConstitutiveLaw::COMPUTE_STRESS) ||
        !r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR)) {
        // Preserve the inherited single-output and no-output paths, including
        // their strain preparation and output-buffer contracts.
        BaseType::CalculateMaterialResponsePK2(rValues);
        return;
    }

    // Match ElasticIsotropic3D::CalculateMaterialResponsePK2 on the pinned
    // Core: prepare the caller's strain vector once, including initial strain.
    auto& r_strain = rValues.GetStrainVector();
    if (r_options.IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
        CalculateCauchyGreenStrain(rValues, r_strain);
    }
    this->template AddInitialStrainVectorContribution<ConstitutiveLaw::StrainVectorType>(r_strain);

    // Integrate is a const, fixed-committed-history map. Both outputs must use
    // this same result. No cross-call cache and no commit during trial calls.
    const IntegrationResult result = Integrate(r_strain, rValues.GetMaterialProperties());
    auto& r_stress = rValues.GetStressVector();
    if (r_stress.size() != 3) {
        r_stress.resize(3, false);
    }
    for (SizeType i = 0; i < 3; ++i) {
        r_stress[i] = result.stress[i];
        mTrialStress[i] = result.stress[i];
    }
    mTrialStressIsValid = true;
    // As in the inherited path, the externally returned stress includes the
    // initial stress, but the internal trial stress remains the return result.
    this->template AddInitialStressVectorContribution<ConstitutiveLaw::StressVectorType>(r_stress);

    auto& r_tangent = rValues.GetConstitutiveMatrix();
    if (r_tangent.size1() != 3 || r_tangent.size2() != 3) {
        r_tangent.resize(3, 3, false);
    }
    for (SizeType i = 0; i < 3; ++i) {
        for (SizeType j = 0; j < 3; ++j) {
            r_tangent(i, j) = result.tangent[i][j];
        }
    }

    KRATOS_CATCH("");
}

void PlaneStressJ2ProjectedLaw::CalculatePK2Stress(
    const ConstitutiveLaw::StrainVectorType& rStrainVector,
    ConstitutiveLaw::StressVectorType& rStressVector,
    ConstitutiveLaw::Parameters& rValues)
{
    const IntegrationResult result = Integrate(rStrainVector, rValues.GetMaterialProperties());
    if (rStressVector.size() != 3) {
        rStressVector.resize(3, false);
    }
    for (SizeType i = 0; i < 3; ++i) {
        rStressVector[i] = result.stress[i];
        mTrialStress[i] = result.stress[i];
    }
    mTrialStressIsValid = true;
}

void PlaneStressJ2ProjectedLaw::CalculateElasticMatrix(
    ConstitutiveLaw::VoigtSizeMatrixType& rConstitutiveMatrix,
    ConstitutiveLaw::Parameters& rValues)
{
    const IntegrationResult result = Integrate(rValues.GetStrainVector(), rValues.GetMaterialProperties());
    if (rConstitutiveMatrix.size1() != 3 || rConstitutiveMatrix.size2() != 3) {
        rConstitutiveMatrix.resize(3, 3, false);
    }
    for (SizeType i = 0; i < 3; ++i) {
        mTrialStress[i] = result.stress[i];
        for (SizeType j = 0; j < 3; ++j) {
            rConstitutiveMatrix(i, j) = result.tangent[i][j];
        }
    }
    mTrialStressIsValid = true;
}

ConstitutiveLaw::StrainVectorType PlaneStressJ2ProjectedLaw::CurrentTargetStrain(
    ConstitutiveLaw::Parameters& rValues)
{
    ConstitutiveLaw::StrainVectorType target = rValues.GetStrainVector();
    if (rValues.GetOptions().IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
        BaseType::CalculateCauchyGreenStrain(rValues, target);
    }
    this->template AddInitialStrainVectorContribution<Vector>(target);
    return target;
}

void PlaneStressJ2ProjectedLaw::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    const ConstitutiveLaw::StrainVectorType target = CurrentTargetStrain(rValues);
    const IntegrationResult result = Integrate(target, rValues.GetMaterialProperties());
    for (SizeType i = 0; i < 3; ++i) {
        mCommittedStrain[i] = target[i];
        mCommittedStress[i] = result.stress[i];
        mTrialStress[i] = result.stress[i];
    }
    mTrialStressIsValid = true;
    for (SizeType i = 0; i < 4; ++i) {
        mCommittedPlasticStrainTensor[i] = result.plastic_strain_tensor[i];
    }
    mEquivalentPlasticStrain = result.alpha;
    mPlasticDissipation = result.plastic_dissipation;
}

void PlaneStressJ2ProjectedLaw::FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void PlaneStressJ2ProjectedLaw::FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void PlaneStressJ2ProjectedLaw::FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

bool PlaneStressJ2ProjectedLaw::Has(const Variable<double>& rThisVariable)
{
    if (rThisVariable == EQUIVALENT_PLASTIC_STRAIN ||
        rThisVariable == ACCUMULATED_PLASTIC_STRAIN ||
        rThisVariable == SHELL_CL_EQUIVALENT_PLASTIC_STRAIN ||
        rThisVariable == PLASTIC_DISSIPATION ||
        rThisVariable == SHELL_CL_PLASTIC_DISSIPATION ||
        rThisVariable == VON_MISES_STRESS ||
        rThisVariable == STRAIN_ENERGY) {
        return true;
    }
    return BaseType::Has(rThisVariable);
}

bool PlaneStressJ2ProjectedLaw::Has(const Variable<Vector>& rThisVariable)
{
    if (rThisVariable == PLASTIC_STRAIN_VECTOR || rThisVariable == SHELL_CL_PLASTIC_STRAIN_VECTOR) {
        return true;
    }
    return BaseType::Has(rThisVariable);
}

bool PlaneStressJ2ProjectedLaw::Has(const Variable<Matrix>& rThisVariable)
{
    if (rThisVariable == PLASTIC_STRAIN_TENSOR) {
        return true;
    }
    return BaseType::Has(rThisVariable);
}

double& PlaneStressJ2ProjectedLaw::GetValue(const Variable<double>& rThisVariable, double& rValue)
{
    if (rThisVariable == EQUIVALENT_PLASTIC_STRAIN ||
        rThisVariable == ACCUMULATED_PLASTIC_STRAIN ||
        rThisVariable == SHELL_CL_EQUIVALENT_PLASTIC_STRAIN) {
        rValue = mEquivalentPlasticStrain;
        return rValue;
    }
    if (rThisVariable == PLASTIC_DISSIPATION || rThisVariable == SHELL_CL_PLASTIC_DISSIPATION) {
        rValue = mPlasticDissipation;
        return rValue;
    }
    if (rThisVariable == VON_MISES_STRESS) {
        const Vector& r_stress = mTrialStressIsValid ? mTrialStress : mCommittedStress;
        const Array3 stress{r_stress[0], r_stress[1], r_stress[2]};
        rValue = PlaneStressVonMises(stress);
        return rValue;
    }
    return BaseType::GetValue(rThisVariable, rValue);
}

Vector& PlaneStressJ2ProjectedLaw::GetValue(const Variable<Vector>& rThisVariable, Vector& rValue)
{
    if (rThisVariable == PLASTIC_STRAIN_VECTOR || rThisVariable == SHELL_CL_PLASTIC_STRAIN_VECTOR) {
        if (rValue.size() != 3) {
            rValue.resize(3, false);
        }
        rValue[0] = mCommittedPlasticStrainTensor[0];
        rValue[1] = mCommittedPlasticStrainTensor[1];
        rValue[2] = 2.0 * mCommittedPlasticStrainTensor[3];
        return rValue;
    }
    return BaseType::GetValue(rThisVariable, rValue);
}

Matrix& PlaneStressJ2ProjectedLaw::GetValue(const Variable<Matrix>& rThisVariable, Matrix& rValue)
{
    if (rThisVariable == PLASTIC_STRAIN_TENSOR) {
        if (rValue.size1() != 3 || rValue.size2() != 3) {
            rValue.resize(3, 3, false);
        }
        rValue.clear();
        rValue(0,0) = mCommittedPlasticStrainTensor[0];
        rValue(1,1) = mCommittedPlasticStrainTensor[1];
        rValue(2,2) = mCommittedPlasticStrainTensor[2];
        rValue(0,1) = mCommittedPlasticStrainTensor[3];
        rValue(1,0) = mCommittedPlasticStrainTensor[3];
        return rValue;
    }
    return BaseType::GetValue(rThisVariable, rValue);
}

double& PlaneStressJ2ProjectedLaw::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<double>& rThisVariable,
    double& rValue)
{
    if (rThisVariable == EQUIVALENT_PLASTIC_STRAIN ||
        rThisVariable == ACCUMULATED_PLASTIC_STRAIN ||
        rThisVariable == SHELL_CL_EQUIVALENT_PLASTIC_STRAIN ||
        rThisVariable == PLASTIC_DISSIPATION ||
        rThisVariable == SHELL_CL_PLASTIC_DISSIPATION ||
        rThisVariable == VON_MISES_STRESS ||
        rThisVariable == STRAIN_ENERGY) {
        const ConstitutiveLaw::StrainVectorType target = CurrentTargetStrain(rValues);
        const IntegrationResult result = Integrate(target, rValues.GetMaterialProperties());
        if (rThisVariable == EQUIVALENT_PLASTIC_STRAIN ||
            rThisVariable == ACCUMULATED_PLASTIC_STRAIN ||
            rThisVariable == SHELL_CL_EQUIVALENT_PLASTIC_STRAIN) {
            rValue = result.alpha;
        } else if (rThisVariable == PLASTIC_DISSIPATION || rThisVariable == SHELL_CL_PLASTIC_DISSIPATION) {
            rValue = result.plastic_dissipation;
        } else if (rThisVariable == STRAIN_ENERGY) {
            const Properties& r_properties = rValues.GetMaterialProperties();
            const double E = r_properties[YOUNG_MODULUS];
            const double nu = r_properties[POISSON_RATIO];
            const double sx = result.stress[0];
            const double sy = result.stress[1];
            const double txy = result.stress[2];
            // Recoverable elastic energy under plane stress: 1/2 sigma^T S_ps sigma.
            rValue = 0.5 / E * (
                sx * sx + sy * sy - 2.0 * nu * sx * sy
                + 2.0 * (1.0 + nu) * txy * txy
            );
        } else {
            rValue = result.q_final;
        }
        return rValue;
    }
    return BaseType::CalculateValue(rValues, rThisVariable, rValue);
}

Vector& PlaneStressJ2ProjectedLaw::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<Vector>& rThisVariable,
    Vector& rValue)
{
    if (rThisVariable == PLASTIC_STRAIN_VECTOR || rThisVariable == SHELL_CL_PLASTIC_STRAIN_VECTOR) {
        const ConstitutiveLaw::StrainVectorType target = CurrentTargetStrain(rValues);
        const IntegrationResult result = Integrate(target, rValues.GetMaterialProperties());
        if (rValue.size() != 3) {
            rValue.resize(3, false);
        }
        rValue[0] = result.plastic_strain_tensor[0];
        rValue[1] = result.plastic_strain_tensor[1];
        rValue[2] = 2.0 * result.plastic_strain_tensor[3];
        return rValue;
    }
    return BaseType::CalculateValue(rValues, rThisVariable, rValue);
}

Matrix& PlaneStressJ2ProjectedLaw::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<Matrix>& rThisVariable,
    Matrix& rValue)
{
    if (rThisVariable == PLASTIC_STRAIN_TENSOR) {
        const ConstitutiveLaw::StrainVectorType target = CurrentTargetStrain(rValues);
        const IntegrationResult result = Integrate(target, rValues.GetMaterialProperties());
        if (rValue.size1() != 3 || rValue.size2() != 3) {
            rValue.resize(3, 3, false);
        }
        rValue.clear();
        rValue(0,0) = result.plastic_strain_tensor[0];
        rValue(1,1) = result.plastic_strain_tensor[1];
        rValue(2,2) = result.plastic_strain_tensor[2];
        rValue(0,1) = result.plastic_strain_tensor[3];
        rValue(1,0) = result.plastic_strain_tensor[3];
        return rValue;
    }
    return BaseType::CalculateValue(rValues, rThisVariable, rValue);
}

int PlaneStressJ2ProjectedLaw::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const int base_check = BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(YIELD_STRESS))
        << "PlaneStressJ2ProjectedLaw requires YIELD_STRESS." << std::endl;
    KRATOS_ERROR_IF_NOT(std::isfinite(rMaterialProperties[YIELD_STRESS]) && rMaterialProperties[YIELD_STRESS] > 0.0)
        << "YIELD_STRESS must be positive and finite." << std::endl;
    return base_check;
}

} // namespace Kratos
