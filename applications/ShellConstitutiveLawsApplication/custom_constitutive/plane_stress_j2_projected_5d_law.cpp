#include "custom_constitutive/plane_stress_j2_projected_5d_law.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "constitutive_laws_application_variables.h"
#include "includes/mat_variables.h"
#include "shell_constitutive_laws_application_variables.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{
namespace
{
constexpr double YieldTolerance = 1.0e-12;
constexpr double RootTolerance = 1.0e-12;
constexpr int MaxCorrections = 16;

template<class T>
bool IsFinite(const T& rValues)
{
    return std::all_of(rValues.begin(), rValues.end(),
        [](double value) { return std::isfinite(value); });
}

void RequireZero(const Properties& rProperties, const Variable<double>& rVariable)
{
    KRATOS_ERROR_IF(rProperties.Has(rVariable) && rProperties[rVariable] != 0.0)
        << "PlaneStressJ2Projected5DLaw requires zero " << rVariable.Name() << std::endl;
}

double RequiredValue(const Properties& rProperties, const Variable<double>& rVariable)
{
    KRATOS_ERROR_IF_NOT(rProperties.Has(rVariable))
        << "PlaneStressJ2Projected5DLaw requires " << rVariable.Name() << std::endl;
    return rProperties[rVariable];
}
}

struct PlaneStressJ2Projected5DLaw::Material
{
    double E;
    double nu;
    double fy;
    double normal;
    double shear;
    double a;
    double b;

    explicit Material(const Properties& rProperties)
        : E(RequiredValue(rProperties, YOUNG_MODULUS)),
          nu(RequiredValue(rProperties, POISSON_RATIO)),
          fy(RequiredValue(rProperties, YIELD_STRESS))
    {
        KRATOS_ERROR_IF_NOT(std::isfinite(E) && E > 0.0)
            << "YOUNG_MODULUS must be positive and finite." << std::endl;
        KRATOS_ERROR_IF_NOT(std::isfinite(nu) && nu > -1.0 && nu < 0.5)
            << "POISSON_RATIO must satisfy -1 < nu < 0.5." << std::endl;
        KRATOS_ERROR_IF_NOT(std::isfinite(fy) && fy > 0.0)
            << "YIELD_STRESS must be positive and finite." << std::endl;

        RequireZero(rProperties, SHELL_CL_ISOTROPIC_HARDENING_MODULUS);
        RequireZero(rProperties, ISOTROPIC_HARDENING_MODULUS);
        RequireZero(rProperties, KINEMATIC_HARDENING_MODULUS);
        RequireZero(rProperties, REFERENCE_HARDENING_MODULUS);
        RequireZero(rProperties, INFINITY_HARDENING_MODULUS);
        RequireZero(rProperties, HARDENING_MODULUS_1D);
        RequireZero(rProperties, HARDENING_EXPONENT);
        KRATOS_ERROR_IF(rProperties.Has(HARDENING_PARAMETERS) ||
            rProperties.Has(KINEMATIC_HARDENING_TYPE) ||
            (rProperties.Has(HARDENING_CURVE) && rProperties[HARDENING_CURVE] != 3))
            << "PlaneStressJ2Projected5DLaw supports only perfect plasticity." << std::endl;

        normal = E / ((1.0 - nu) * (1.0 + nu));
        b = E / (1.0 + nu);
        shear = 0.5 * b;
        a = E / (3.0 * (1.0 - nu));
        KRATOS_ERROR_IF_NOT(std::isfinite(normal) && std::isfinite(b) && a > 0.0 &&
            b >= a && shear > 0.0)
            << "PlaneStressJ2Projected5DLaw has unrepresentable elastic stiffnesses." << std::endl;
        // The exact inequality is strict. Adjacent floating-point values below
        // nu=0.5 can round both stiffnesses to the same positive value.
    }

    Retained ElasticStress(const Retained& rStrain) const
    {
        return {normal * (rStrain[0] + nu * rStrain[1]),
                normal * (rStrain[1] + nu * rStrain[0]),
                shear * rStrain[2], shear * rStrain[3], shear * rStrain[4]};
    }
};

ConstitutiveLaw::Pointer PlaneStressJ2Projected5DLaw::Clone() const
{
    return Kratos::make_shared<PlaneStressJ2Projected5DLaw>(*this);
}

void PlaneStressJ2Projected5DLaw::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mOptions = PLANE_STRESS_LAW | INFINITESIMAL_STRAINS | ISOTROPIC;
    rFeatures.mStrainMeasures = {StrainMeasure_Infinitesimal};
    rFeatures.mSpaceDimension = WorkingSpaceDimension();
    rFeatures.mStrainSize = GetStrainSize();
}

void PlaneStressJ2Projected5DLaw::CheckInitialState() const
{
    KRATOS_ERROR_IF(HasInitialState())
        << "PlaneStressJ2Projected5DLaw does not support an external InitialState." << std::endl;
}

int PlaneStressJ2Projected5DLaw::Check(const Properties& rProperties,
    const GeometryType&, const ProcessInfo&) const
{
    CheckInitialState();
    const Material material(rProperties);
    return 0;
}

void PlaneStressJ2Projected5DLaw::InitializeMaterial(const Properties& rProperties,
    const GeometryType&, const Vector&)
{
    CheckInitialState();
    const Material material(rProperties);
    mCommitted = {};
}

PlaneStressJ2Projected5DLaw::State PlaneStressJ2Projected5DLaw::Integrate(
    Parameters& rValues, const Material& rMaterial, Tangent* pTangent) const
{
    CheckInitialState();
    KRATOS_ERROR_IF_NOT(rValues.GetOptions().Is(USE_ELEMENT_PROVIDED_STRAIN))
        << "PlaneStressJ2Projected5DLaw requires element-provided infinitesimal strains." << std::endl;
    const auto& r_target = rValues.GetStrainVector();
    KRATOS_ERROR_IF(r_target.size() != GetStrainSize() || !IsFinite(r_target))
        << "PlaneStressJ2Projected5DLaw requires five finite strain entries (xx, yy, xy, yz, xz)."
        << std::endl;

    State result = mCommitted;
    std::copy(r_target.begin(), r_target.end(), result.strain.begin());
    Retained increment;
    for (std::size_t i = 0; i < increment.size(); ++i) {
        increment[i] = result.strain[i] - mCommitted.strain[i];
    }
    const auto elastic_increment = rMaterial.ElasticStress(increment);
    for (std::size_t i = 0; i < increment.size(); ++i) {
        result.stress[i] += elastic_increment[i];
    }
    KRATOS_ERROR_IF_NOT(IsFinite(result.stress)) << "Non-finite elastic predictor." << std::endl;

    const auto& [sx, sy, txy, tyz, txz] = result.stress;
    const Retained trial{0.5 * sx + 0.5 * sy, 0.5 * sx - 0.5 * sy, txy, tyz, txz};
    const double mean = std::abs(trial[0]);
    const double dev = std::sqrt(3.0) * std::hypot(trial[1], trial[2], std::hypot(trial[3], trial[4]));
    const double q_trial = std::hypot(mean, dev);
    KRATOS_ERROR_IF_NOT(std::isfinite(q_trial)) << "Non-finite trial equivalent stress." << std::endl;

    result.equivalent_stress = q_trial;
    result.corrections = 0;
    const auto& [E, nu, fy, normal, G, a, b] = rMaterial;
    if (q_trial <= fy * (1.0 + YieldTolerance)) {
        if (pTangent != nullptr) {
            *pTangent = {{{normal, nu * normal, 0.0, 0.0, 0.0},
                          {nu * normal, normal, 0.0, 0.0, 0.0},
                          {0.0, 0.0, G, 0.0, 0.0},
                          {0.0, 0.0, 0.0, G, 0.0},
                          {0.0, 0.0, 0.0, 0.0, G}}};
        }
        return result;
    }

    // F/fy^2. Divide each mode before squaring to avoid large trial squares.
    const auto residual = [=](double kappa) {
        const double da = 1.0 + a * kappa;
        const double db = 1.0 + b * kappa;
        const double u = (mean / da) / fy;
        const double v = (dev / db) / fy;
        return u * u + v * v - 1.0;
    };
    const double distance = q_trial / fy - 1.0;
    const double lower = distance / b;
    const double upper = distance / a;
    KRATOS_ERROR_IF_NOT(std::isfinite(upper) && lower >= 0.0 && upper >= lower)
        << "Invalid J2 scalar consistency interval." << std::endl;

    constexpr double eps = std::numeric_limits<double>::epsilon();
    const double f_lower = residual(lower);
    const double f_upper = residual(upper);
    KRATOS_ERROR_IF_NOT(std::isfinite(f_lower) && std::isfinite(f_upper) &&
        f_lower >= -128.0 * eps && f_upper <= 128.0 * eps)
        << "J2 scalar consistency interval does not enclose the root." << std::endl;

    double kappa = lower;
    double f = f_lower;
    while (std::abs(f) > RootTolerance) {
        KRATOS_ERROR_IF(result.corrections == MaxCorrections)
            << "J2 scalar consistency failed after " << MaxCorrections << " corrections. F/fy^2="
            << f << std::endl;
        const double da = 1.0 + a * kappa;
        const double db = 1.0 + b * kappa;
        const double u = (mean / da) / fy;
        const double v = (dev / db) / fy;
        const double df = -2.0 * ((a / da) * u * u + (b / db) * v * v);
        KRATOS_ERROR_IF_NOT(std::isfinite(df) && df < 0.0)
            << "Invalid J2 scalar consistency derivative." << std::endl;
        const double next = kappa - f / df;
        const double guard = 256.0 * eps * std::max({std::abs(kappa), std::abs(next), 1.0});
        KRATOS_ERROR_IF(!std::isfinite(next) || next + guard < kappa || next > upper + guard)
            << "J2 scalar Newton left its monotone interval." << std::endl;
        kappa = next;
        f = residual(kappa);
        KRATOS_ERROR_IF_NOT(std::isfinite(f)) << "Non-finite J2 consistency residual." << std::endl;
        ++result.corrections;
    }

    const double rm = 1.0 / (1.0 + a * kappa);
    const double rb = 1.0 / (1.0 + b * kappa);
    const Retained modal{trial[0] * rm, trial[1] * rb, trial[2] * rb, trial[3] * rb, trial[4] * rb};
    const auto& [m, d, xy, yz, xz] = modal;
    result.stress = {m + d, m - d, xy, yz, xz};
    result.equivalent_stress = std::hypot(mean * rm, dev * rb);

    const Tensor deviator{m / 3.0 + d, m / 3.0 - d, -2.0 * (m / 3.0), xy, yz, xz};
    for (std::size_t i = 0; i < deviator.size(); ++i) {
        result.plastic[i] += kappa * deviator[i];
    }
    const double delta_alpha = (2.0 / 3.0) * fy * kappa;
    result.alpha += delta_alpha;
    result.dissipation += fy * delta_alpha;
    KRATOS_ERROR_IF_NOT(IsFinite(result.stress) && IsFinite(result.plastic) &&
        std::isfinite(result.alpha) && std::isfinite(result.dissipation))
        << "Non-finite projected J2 return or history." << std::endl;
    KRATOS_ERROR_IF(std::abs(result.equivalent_stress / fy - 1.0) > 1.0e-9)
        << "Projected J2 return failed yield consistency." << std::endl;
    const double trace = result.plastic[0] + result.plastic[1] + result.plastic[2];
    KRATOS_ERROR_IF(std::abs(trace) > 1.0e-11)
        << "Projected J2 plastic strain lost incompressibility." << std::endl;

    if (pTangent != nullptr) {
        // Apply T^-1 [R - h (n^T R)/(n^T h)] T D_e column by column.
        // Scaling y by fy leaves the rank-one term unchanged.
        const Retained n{m / fy, 3.0 * (d / fy), 3.0 * (xy / fy), 3.0 * (yz / fy), 3.0 * (xz / fy)};
        const Retained h{-rm * (a / b) * (m / fy), -rb * (d / fy), -rb * (xy / fy),
                         -rb * (yz / fy), -rb * (xz / fy)};
        const double denominator = std::inner_product(n.begin(), n.end(), h.begin(), 0.0);
        KRATOS_ERROR_IF_NOT(std::isfinite(denominator) && denominator < 0.0)
            << "Invalid projected J2 tangent denominator." << std::endl;
        const double normal_mean = rm * (E / (2.0 * (1.0 - nu)));
        const double modal_shear = rb * G;
        for (std::size_t j = 0; j < modal.size(); ++j) {
            Retained column{};
            if (j < 2) {
                column[0] = normal_mean;
                column[1] = j == 0 ? modal_shear : -modal_shear;
            } else {
                column[j] = modal_shear;
            }
            const double factor = std::inner_product(n.begin(), n.end(), column.begin(), 0.0) / denominator;
            for (std::size_t i = 0; i < modal.size(); ++i) {
                column[i] -= h[i] * factor;
            }
            (*pTangent)[0][j] = column[0] + column[1];
            (*pTangent)[1][j] = column[0] - column[1];
            for (std::size_t i = 2; i < modal.size(); ++i) {
                (*pTangent)[i][j] = column[i];
            }
            KRATOS_ERROR_IF_NOT(IsFinite(column) && std::isfinite((*pTangent)[0][j]) &&
                std::isfinite((*pTangent)[1][j])) << "Non-finite projected J2 tangent." << std::endl;
        }
    }
    return result;
}

void PlaneStressJ2Projected5DLaw::CalculateMaterialResponseCauchy(Parameters& rValues)
{
    const auto& r_flags = rValues.GetOptions();
    const bool stress = r_flags.Is(COMPUTE_STRESS);
    const bool tangent = r_flags.Is(COMPUTE_CONSTITUTIVE_TENSOR);
    if (!stress && !tangent) {
        return;
    }

    Tangent matrix;
    const auto result = Integrate(rValues, Material(rValues.GetMaterialProperties()), tangent ? &matrix : nullptr);
    if (stress) {
        VectorValue(CAUCHY_STRESS_VECTOR, rValues.GetStressVector(), result);
    }
    if (tangent) {
        auto& r_output = rValues.GetConstitutiveMatrix();
        if (r_output.size1() != GetStrainSize() || r_output.size2() != GetStrainSize()) {
            r_output.resize(GetStrainSize(), GetStrainSize(), false);
        }
        for (std::size_t i = 0; i < matrix.size(); ++i) {
            for (std::size_t j = 0; j < matrix[i].size(); ++j) {
                r_output(i, j) = matrix[i][j];
            }
        }
    }
}

// These four infinitesimal entry points share the same work-conjugate response.
void PlaneStressJ2Projected5DLaw::CalculateMaterialResponsePK1(Parameters& rValues)
{
    CalculateMaterialResponseCauchy(rValues);
}

void PlaneStressJ2Projected5DLaw::CalculateMaterialResponsePK2(Parameters& rValues)
{
    CalculateMaterialResponseCauchy(rValues);
}

void PlaneStressJ2Projected5DLaw::CalculateMaterialResponseKirchhoff(Parameters& rValues)
{
    CalculateMaterialResponseCauchy(rValues);
}

void PlaneStressJ2Projected5DLaw::FinalizeMaterialResponseCauchy(Parameters& rValues)
{
    mCommitted = Integrate(rValues, Material(rValues.GetMaterialProperties()));
}

void PlaneStressJ2Projected5DLaw::FinalizeMaterialResponsePK1(Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void PlaneStressJ2Projected5DLaw::FinalizeMaterialResponsePK2(Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void PlaneStressJ2Projected5DLaw::FinalizeMaterialResponseKirchhoff(Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

bool PlaneStressJ2Projected5DLaw::Has(const Variable<double>& rVariable)
{
    return rVariable == EQUIVALENT_PLASTIC_STRAIN || rVariable == ACCUMULATED_PLASTIC_STRAIN ||
        rVariable == SHELL_CL_EQUIVALENT_PLASTIC_STRAIN || rVariable == PLASTIC_DISSIPATION ||
        rVariable == SHELL_CL_PLASTIC_DISSIPATION || rVariable == VON_MISES_STRESS;
}

bool PlaneStressJ2Projected5DLaw::Has(const Variable<int>& rVariable)
{
    return rVariable == SHELL_CL_LOCAL_RETURN_ITERATIONS;
}

bool PlaneStressJ2Projected5DLaw::Has(const Variable<Vector>& rVariable)
{
    return rVariable == PLASTIC_STRAIN_VECTOR || rVariable == SHELL_CL_PLASTIC_STRAIN_VECTOR ||
        rVariable == CAUCHY_STRESS_VECTOR;
}

bool PlaneStressJ2Projected5DLaw::Has(const Variable<Matrix>& rVariable)
{
    return rVariable == PLASTIC_STRAIN_TENSOR;
}

double& PlaneStressJ2Projected5DLaw::ScalarValue(const Variable<double>& rVariable,
    double& rValue, const State& rState)
{
    if (rVariable == VON_MISES_STRESS) {
        rValue = rState.equivalent_stress;
    } else if (rVariable == PLASTIC_DISSIPATION || rVariable == SHELL_CL_PLASTIC_DISSIPATION) {
        rValue = rState.dissipation;
    } else {
        rValue = rState.alpha;
    }
    return rValue;
}

Vector& PlaneStressJ2Projected5DLaw::VectorValue(const Variable<Vector>& rVariable,
    Vector& rValue, const State& rState)
{
    if (rValue.size() != rState.stress.size()) {
        rValue.resize(rState.stress.size(), false);
    }
    if (rVariable == CAUCHY_STRESS_VECTOR) {
        std::copy(rState.stress.begin(), rState.stress.end(), rValue.begin());
    } else {
        const auto& [xx, yy, zz, xy, yz, xz] = rState.plastic;
        rValue[0] = xx;
        rValue[1] = yy;
        rValue[2] = 2.0 * xy;
        rValue[3] = 2.0 * yz;
        rValue[4] = 2.0 * xz;
    }
    return rValue;
}

Matrix& PlaneStressJ2Projected5DLaw::TensorValue(Matrix& rValue, const State& rState)
{
    rValue.resize(3, 3, false);
    const auto& [xx, yy, zz, xy, yz, xz] = rState.plastic;
    rValue(0, 0) = xx;
    rValue(1, 1) = yy;
    rValue(2, 2) = zz;
    rValue(0, 1) = rValue(1, 0) = xy;
    rValue(1, 2) = rValue(2, 1) = yz;
    rValue(0, 2) = rValue(2, 0) = xz;
    return rValue;
}

double& PlaneStressJ2Projected5DLaw::GetValue(const Variable<double>& rVariable, double& rValue)
{
    return Has(rVariable) ? ScalarValue(rVariable, rValue, mCommitted) :
        ConstitutiveLaw::GetValue(rVariable, rValue);
}

int& PlaneStressJ2Projected5DLaw::GetValue(const Variable<int>& rVariable, int& rValue)
{
    if (Has(rVariable)) {
        rValue = mCommitted.corrections;
        return rValue;
    }
    return ConstitutiveLaw::GetValue(rVariable, rValue);
}

Vector& PlaneStressJ2Projected5DLaw::GetValue(const Variable<Vector>& rVariable, Vector& rValue)
{
    return Has(rVariable) ? VectorValue(rVariable, rValue, mCommitted) :
        ConstitutiveLaw::GetValue(rVariable, rValue);
}

Matrix& PlaneStressJ2Projected5DLaw::GetValue(const Variable<Matrix>& rVariable, Matrix& rValue)
{
    return Has(rVariable) ? TensorValue(rValue, mCommitted) : ConstitutiveLaw::GetValue(rVariable, rValue);
}

double& PlaneStressJ2Projected5DLaw::CalculateValue(Parameters& rValues,
    const Variable<double>& rVariable, double& rValue)
{
    if (!Has(rVariable) && rVariable != STRAIN_ENERGY) {
        return ConstitutiveLaw::CalculateValue(rValues, rVariable, rValue);
    }
    const Material material(rValues.GetMaterialProperties());
    const auto result = Integrate(rValues, material);
    if (rVariable == STRAIN_ENERGY) {
        const auto& [sx, sy, xy, yz, xz] = result.stress;
        rValue = 0.5 * (sx * (sx / material.E - material.nu * (sy / material.E)) +
                       sy * (sy / material.E - material.nu * (sx / material.E)) +
                       xy * (xy / material.shear) + yz * (yz / material.shear) + xz * (xz / material.shear));
        KRATOS_ERROR_IF_NOT(std::isfinite(rValue)) << "Non-finite elastic energy density." << std::endl;
        return rValue;
    }
    return ScalarValue(rVariable, rValue, result);
}

int& PlaneStressJ2Projected5DLaw::CalculateValue(Parameters& rValues,
    const Variable<int>& rVariable, int& rValue)
{
    if (Has(rVariable)) {
        rValue = Integrate(rValues, Material(rValues.GetMaterialProperties())).corrections;
        return rValue;
    }
    return ConstitutiveLaw::CalculateValue(rValues, rVariable, rValue);
}

Vector& PlaneStressJ2Projected5DLaw::CalculateValue(Parameters& rValues,
    const Variable<Vector>& rVariable, Vector& rValue)
{
    return Has(rVariable) ?
        VectorValue(rVariable, rValue, Integrate(rValues, Material(rValues.GetMaterialProperties()))) :
        ConstitutiveLaw::CalculateValue(rValues, rVariable, rValue);
}

Matrix& PlaneStressJ2Projected5DLaw::CalculateValue(Parameters& rValues,
    const Variable<Matrix>& rVariable, Matrix& rValue)
{
    return Has(rVariable) ?
        TensorValue(rValue, Integrate(rValues, Material(rValues.GetMaterialProperties()))) :
        ConstitutiveLaw::CalculateValue(rValues, rVariable, rValue);
}

void PlaneStressJ2Projected5DLaw::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw);
    rSerializer.save("RetainedStrain", mCommitted.strain);
    rSerializer.save("RetainedStress", mCommitted.stress);
    rSerializer.save("PlasticTensor", mCommitted.plastic);
    rSerializer.save("Alpha", mCommitted.alpha);
    rSerializer.save("Dissipation", mCommitted.dissipation);
    rSerializer.save("EquivalentStress", mCommitted.equivalent_stress);
    rSerializer.save("Corrections", mCommitted.corrections);
}

void PlaneStressJ2Projected5DLaw::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw);
    rSerializer.load("RetainedStrain", mCommitted.strain);
    rSerializer.load("RetainedStress", mCommitted.stress);
    rSerializer.load("PlasticTensor", mCommitted.plastic);
    rSerializer.load("Alpha", mCommitted.alpha);
    rSerializer.load("Dissipation", mCommitted.dissipation);
    rSerializer.load("EquivalentStress", mCommitted.equivalent_stress);
    rSerializer.load("Corrections", mCommitted.corrections);
}

} // namespace Kratos
