#include "custom_constitutive/thickness_integrated_plane_stress_j2_projected_5d_section_law.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/plane_stress_j2_projected_5d_law.h"
#include "includes/mat_variables.h"
#include "shell_constitutive_laws_application_variables.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{
namespace
{
constexpr double WeightTolerance = 1.0e-12;
constexpr double FirstMomentTolerance = 1.0e-12;
constexpr double SecondMomentTolerance = 1.0e-11;
constexpr double SymmetryTolerance = 1.0e-14;

template <class TContainerType>
bool AllFinite(const TContainerType& rValues)
{
    return std::all_of(rValues.begin(), rValues.end(),
        [](double value) { return std::isfinite(value); });
}

bool MatrixIsFinite(const Matrix& rValues)
{
    return std::all_of(rValues.data().begin(), rValues.data().end(),
        [](double value) { return std::isfinite(value); });
}

const Properties& HomogeneousSubProperties(const Properties& rProperties)
{
    KRATOS_ERROR_IF(rProperties.GetSubProperties().size() != 1)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires exactly one homogeneous "
        << "material sub-property; found " << rProperties.GetSubProperties().size()
        << ". Heterogeneous layer stacks are not supported by this section law." << std::endl;
    const Properties& r_sub = *(rProperties.GetSubProperties().begin());
    KRATOS_ERROR_IF_NOT(r_sub.Has(CONSTITUTIVE_LAW))
        << "The homogeneous material sub-property of "
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw must define CONSTITUTIVE_LAW."
        << std::endl;
    return r_sub;
}

/// The five-component layer map integrates the transverse shear of the inner
/// law itself, so a separately supplied shear modulus would be an inconsistent
/// duplicate.
void RejectShearOverrides(const Properties& rProperties, const char* pScope)
{
    KRATOS_ERROR_IF(rProperties.Has(SHEAR_MODULUS_YZ) || rProperties.Has(SHEAR_MODULUS_XZ))
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw derives both transverse shear "
        << "components from the five-component layer law; the " << pScope
        << " Properties must not define SHEAR_MODULUS_YZ or SHEAR_MODULUS_XZ." << std::endl;
}

void RequireCenteredSection(const Properties& rProperties, const char* pScope)
{
    if (rProperties.Has(SHELL_OFFSET) && rProperties[SHELL_OFFSET] != 0.0) {
        KRATOS_ERROR << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw supports only a "
                     << "centered section; the " << pScope << " Properties define SHELL_OFFSET = "
                     << rProperties[SHELL_OFFSET] << " mm." << std::endl;
    }
}

double RequireValue(const Properties& rProperties, const Variable<double>& rVariable,
    const char* pLaw, const char* pScope)
{
    KRATOS_ERROR_IF_NOT(rProperties.Has(rVariable))
        << pLaw << ": the " << pScope << " Properties must define " << rVariable.Name() << "."
        << std::endl;
    return rProperties[rVariable];
}
} // unnamed namespace

ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::
    ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw(
        const ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw& rOther)
    : ConstitutiveLaw(rOther),
      mLayerCoordinates(rOther.mLayerCoordinates),
      mLayerWeights(rOther.mLayerWeights),
      mLayerProfile(rOther.mLayerProfile),
      mThickness(rOther.mThickness),
      mThicknessPoints(rOther.mThicknessPoints),
      mYoungModulus(rOther.mYoungModulus),
      mPoissonRatio(rOther.mPoissonRatio),
      mYieldStress(rOther.mYieldStress),
      mDensity(rOther.mDensity),
      mHasDensity(rOther.mHasDensity),
      mConfigured(false),
      mpLayerProperties(rOther.mpLayerProperties),
      mpLayerPrototype(rOther.mpLayerPrototype),
      mCommitted()
{
    // Layer laws carry state. A copied section starts from the same committed
    // history but must never share a material instance with its source.
    mCommitted.layers.reserve(rOther.mCommitted.layers.size());
    for (const auto& r_layer : rOther.mCommitted.layers) {
        mCommitted.layers.push_back(r_layer != nullptr ? r_layer->Clone() : nullptr);
    }
    mCommitted.layer_states = rOther.mCommitted.layer_states;
    mCommitted.strain = rOther.mCommitted.strain;
    mCommitted.resultant = rOther.mCommitted.resultant;
    mCommitted.direct_shear = rOther.mCommitted.direct_shear;
    mCommitted.elastic_energy = rOther.mCommitted.elastic_energy;
    mCommitted.plastic_dissipation = rOther.mCommitted.plastic_dissipation;
    mCommitted.thickness_strain_mean = rOther.mCommitted.thickness_strain_mean;
    mCommitted.increments = rOther.mCommitted.increments;
    mConfigured = rOther.mConfigured &&
        mCommitted.layers.size() == mThicknessPoints &&
        mCommitted.layer_states.size() == mThicknessPoints;
}

ConstitutiveLaw::Pointer ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::Clone() const
{
    return Kratos::make_shared<ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw>(*this);
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mOptions = INFINITESIMAL_STRAINS | ISOTROPIC;
    rFeatures.mStrainMeasures = {StrainMeasure_Infinitesimal};
    rFeatures.mSpaceDimension = SectionDimension;
    rFeatures.mStrainSize = SectionSize;
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::CheckInitialState() const
{
    KRATOS_ERROR_IF(HasInitialState())
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw does not support an external "
        << "InitialState; the committed section state is owned by the law." << std::endl;
}

ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::Configuration
ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::ReadConfiguration(const Properties& rProperties)
{
    const Properties& r_sub = HomogeneousSubProperties(rProperties);

    Configuration config;
    config.thickness = RequireValue(rProperties, THICKNESS,
        "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw", "parent section");
    KRATOS_ERROR_IF_NOT(std::isfinite(config.thickness) && config.thickness > 0.0)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a positive finite "
        << "reference THICKNESS; got " << config.thickness << " mm." << std::endl;

    IndexType points = DefaultThicknessPoints;
    if (rProperties.Has(SHELL_CL_SECTION_THICKNESS_POINTS)) {
        const int configured = rProperties[SHELL_CL_SECTION_THICKNESS_POINTS];
        KRATOS_ERROR_IF(configured < static_cast<int>(MinimumThicknessPoints))
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires at least "
            << MinimumThicknessPoints << " thickness points; got " << configured << "." << std::endl;
        KRATOS_ERROR_IF(configured > static_cast<int>(MaximumThicknessPoints))
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw bounds the thickness-point "
            << "allocation at " << MaximumThicknessPoints << " points; got " << configured << "."
            << std::endl;
        KRATOS_ERROR_IF(configured % 2 == 0)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw uses composite Simpson "
            << "integration and requires an odd thickness-point count; got " << configured << "."
            << std::endl;
        points = static_cast<IndexType>(configured);
    }
    config.points = points;

    const auto& r_prototype = r_sub[CONSTITUTIVE_LAW];
    KRATOS_ERROR_IF(r_prototype == nullptr)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a non-null "
        << "CONSTITUTIVE_LAW in the homogeneous material sub-property." << std::endl;
    KRATOS_ERROR_IF(std::dynamic_pointer_cast<PlaneStressJ2Projected5DLaw>(r_prototype) == nullptr)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw supports only "
        << "PlaneStressJ2Projected5DLaw in the homogeneous material sub-property; got "
        << r_prototype->Info() << "." << std::endl;
    KRATOS_ERROR_IF_NOT(r_prototype->GetStrainSize() == LayerSize)
        << "The homogeneous material sub-property must have five strain components; got "
        << r_prototype->GetStrainSize() << "." << std::endl;
    KRATOS_ERROR_IF_NOT(r_prototype->WorkingSpaceDimension() == SectionDimension)
        << "The homogeneous material sub-property must have working-space dimension three; got "
        << r_prototype->WorkingSpaceDimension() << "." << std::endl;

    config.young_modulus = RequireValue(r_sub, YOUNG_MODULUS,
        "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw", "homogeneous material");
    config.poisson_ratio = RequireValue(r_sub, POISSON_RATIO,
        "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw", "homogeneous material");
    config.yield_stress = RequireValue(r_sub, YIELD_STRESS,
        "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw", "homogeneous material");
    KRATOS_ERROR_IF_NOT(std::isfinite(config.young_modulus) && config.young_modulus > 0.0)
        << "The homogeneous material YOUNG_MODULUS must be positive and finite." << std::endl;
    KRATOS_ERROR_IF_NOT(std::isfinite(config.poisson_ratio) && config.poisson_ratio > -1.0 &&
        config.poisson_ratio < 0.5)
        << "The homogeneous material POISSON_RATIO must satisfy -1 < nu < 0.5." << std::endl;
    KRATOS_ERROR_IF_NOT(std::isfinite(config.yield_stress) && config.yield_stress > 0.0)
        << "The homogeneous material YIELD_STRESS must be positive and finite." << std::endl;

    if (rProperties.Has(DENSITY)) {
        config.density = rProperties[DENSITY];
        config.has_density = true;
    } else if (r_sub.Has(DENSITY)) {
        config.density = r_sub[DENSITY];
        config.has_density = true;
    }
    if (config.has_density) {
        KRATOS_ERROR_IF_NOT(std::isfinite(config.density) && config.density > 0.0)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a positive finite "
            << "DENSITY when one is supplied; got " << config.density << "." << std::endl;
    }

    RequireCenteredSection(rProperties, "parent section");
    RequireCenteredSection(r_sub, "homogeneous material");
    RejectShearOverrides(rProperties, "parent section");
    RejectShearOverrides(r_sub, "homogeneous material");

    if (rProperties.Has(POISSON_RATIO) && rProperties[POISSON_RATIO] != config.poisson_ratio) {
        KRATOS_ERROR << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw found an ambiguous "
                     << "POISSON_RATIO: the parent section defines " << rProperties[POISSON_RATIO]
                     << " while the homogeneous material defines " << config.poisson_ratio
                     << ". Supply the homogeneous value only, or make both equal." << std::endl;
    }

    const double half = 0.5 * config.thickness;
    const double step = config.thickness / static_cast<double>(points - 1);
    config.coordinates.resize(points);
    config.weights.resize(points);
    config.profile.resize(points);
    double weight_sum = 0.0;
    double first_moment = 0.0;
    double second_moment = 0.0;
    for (IndexType i = 0; i < points; ++i) {
        const double xi = 1.0 - 2.0 * static_cast<double>(i) / static_cast<double>(points - 1);
        const double z = half * xi;
        const int pattern = (i == 0 || i == points - 1) ? 1 : ((i % 2 == 0) ? 2 : 4);
        const double weight = (step / 3.0) * static_cast<double>(pattern);
        config.coordinates[i] = z;
        config.weights[i] = weight;
        config.profile[i] = ProfileNormalization * (1.0 - xi * xi);
        weight_sum += weight;
        first_moment += weight * z;
        second_moment += weight * z * z;
    }
    KRATOS_ERROR_IF_NOT(AllFinite(config.coordinates) && AllFinite(config.weights) &&
        AllFinite(config.profile))
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw produced a non-finite thickness "
        << "rule for THICKNESS = " << config.thickness << " mm and " << points << " points."
        << std::endl;
    for (const double weight : config.weights) {
        KRATOS_ERROR_IF_NOT(weight > 0.0)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires positive physical "
            << "quadrature weights." << std::endl;
    }
    const double h2 = config.thickness * config.thickness;
    KRATOS_ERROR_IF(std::abs(weight_sum - config.thickness) > WeightTolerance * config.thickness)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw quadrature weights sum to "
        << weight_sum << " instead of " << config.thickness << " mm." << std::endl;
    KRATOS_ERROR_IF(std::abs(first_moment) > FirstMomentTolerance * h2)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw quadrature first moment is "
        << first_moment << " instead of zero." << std::endl;
    const double reference_second_moment = h2 * config.thickness / 12.0;
    KRATOS_ERROR_IF(std::abs(second_moment - reference_second_moment) >
        SecondMomentTolerance * reference_second_moment)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw quadrature second moment is "
        << second_moment << " instead of " << reference_second_moment << "." << std::endl;
    for (IndexType i = 0; i < points; ++i) {
        const IndexType mirror = points - 1 - i;
        KRATOS_ERROR_IF(config.weights[i] != config.weights[mirror])
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires symmetric "
            << "quadrature weights." << std::endl;
        KRATOS_ERROR_IF(std::abs(config.coordinates[i] + config.coordinates[mirror]) >
            SymmetryTolerance * config.thickness)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires symmetric thickness "
            << "coordinates." << std::endl;
        KRATOS_ERROR_IF(std::abs(config.profile[i] - config.profile[mirror]) >
            SymmetryTolerance)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a symmetric shear "
            << "profile." << std::endl;
    }
    KRATOS_ERROR_IF(config.profile.front() != 0.0 || config.profile.back() != 0.0)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires an exactly vanishing "
        << "shear-profile amplitude at both outer surfaces." << std::endl;
    const double middle_coordinate = config.coordinates[(points - 1) / 2];
    KRATOS_ERROR_IF(middle_coordinate != 0.0)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires an exactly centered "
        << "middle thickness point." << std::endl;

    return config;
}

int ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::Check(const Properties& rProperties,
    const GeometryType& rElementGeometry, const ProcessInfo& rCurrentProcessInfo) const
{
    CheckInitialState();
    ReadConfiguration(rProperties);

    const Properties& r_sub = HomogeneousSubProperties(rProperties);
    KRATOS_ERROR_IF(r_sub[CONSTITUTIVE_LAW]->HasInitialState())
        << "The homogeneous material sub-property of "
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw must not define an external "
        << "InitialState." << std::endl;
    r_sub[CONSTITUTIVE_LAW]->Check(r_sub, rElementGeometry, rCurrentProcessInfo);
    return 0;
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::InitializeMaterial(
    const Properties& rProperties, const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    CheckInitialState();
    const Configuration config = ReadConfiguration(rProperties);

    mThickness = config.thickness;
    mThicknessPoints = config.points;
    mYoungModulus = config.young_modulus;
    mPoissonRatio = config.poisson_ratio;
    mYieldStress = config.yield_stress;
    mDensity = config.density;
    mHasDensity = config.has_density;
    mLayerCoordinates = config.coordinates;
    mLayerWeights = config.weights;
    mLayerProfile = config.profile;

    const Properties& r_sub = HomogeneousSubProperties(rProperties);
    KRATOS_ERROR_IF(r_sub[CONSTITUTIVE_LAW]->HasInitialState())
        << "The homogeneous material sub-property of "
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw must not define an external "
        << "InitialState." << std::endl;

    mpLayerProperties = Kratos::make_shared<Properties>(r_sub);
    mpLayerPrototype = r_sub[CONSTITUTIVE_LAW]->Clone();
    KRATOS_ERROR_IF(mpLayerPrototype == nullptr)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw could not clone the homogeneous "
        << "five-component material prototype." << std::endl;

    mCommitted = State();
    mConfigured = false;
    BuildLayerLaws(rElementGeometry, rShapeFunctionsValues);
    SectionDiagnostics(mCommitted);
    ValidateCommittedState(mCommitted);
    mConfigured = true;
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::ResetMaterial(
    const Properties& rProperties, const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    InitializeMaterial(rProperties, rElementGeometry, rShapeFunctionsValues);
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::BuildLayerLaws(
    const GeometryType& rGeometry, const Vector& rShapeFunctionsValues)
{
    mCommitted.layers.clear();
    mCommitted.layer_states.clear();
    mCommitted.layers.reserve(mThicknessPoints);
    mCommitted.layer_states.reserve(mThicknessPoints);
    for (IndexType i = 0; i < mThicknessPoints; ++i) {
        ConstitutiveLaw::Pointer p_layer = mpLayerPrototype->Clone();
        KRATOS_ERROR_IF(p_layer == nullptr)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw could not clone the layer law "
            << "at thickness point " << i << "." << std::endl;
        p_layer->InitializeMaterial(*mpLayerProperties, rGeometry, rShapeFunctionsValues);
        mCommitted.layers.push_back(p_layer);
        mCommitted.layer_states.push_back(ReadLayerState(*p_layer));
    }
}

ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::LayerState
ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::ReadLayerState(
    ConstitutiveLaw& rLayer) const
{
    LayerState state;
    Vector committed_stress;
    rLayer.GetValue(CAUCHY_STRESS_VECTOR, committed_stress);
    KRATOS_ERROR_IF(committed_stress.size() != LayerSize)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a five-component "
        << "committed layer stress; got " << committed_stress.size() << " components." << std::endl;
    std::copy(committed_stress.begin(), committed_stress.end(), state.stress.begin());

    double alpha = 0.0;
    double dissipation = 0.0;
    int corrections = 0;
    Matrix plastic;
    rLayer.GetValue(EQUIVALENT_PLASTIC_STRAIN, alpha);
    rLayer.GetValue(PLASTIC_DISSIPATION, dissipation);
    rLayer.GetValue(SHELL_CL_LOCAL_RETURN_ITERATIONS, corrections);
    rLayer.GetValue(PLASTIC_STRAIN_TENSOR, plastic);

    KRATOS_ERROR_IF(plastic.size1() != 3 || plastic.size2() != 3)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a 3x3 committed plastic "
        << "strain tensor from every layer law; got " << plastic.size1() << "x" << plastic.size2()
        << "." << std::endl;
    state.plastic = {plastic(0, 0), plastic(1, 1), plastic(2, 2),
                     plastic(0, 1), plastic(1, 2), plastic(0, 2)};
    state.alpha = alpha;
    state.dissipation = dissipation;
    state.equivalent_stress = VonMises(state.stress);
    state.thickness_strain = state.plastic[2] -
        mPoissonRatio * (state.stress[0] + state.stress[1]) / mYoungModulus;
    state.corrections = corrections;

    KRATOS_ERROR_IF_NOT(AllFinite(state.stress) && AllFinite(state.plastic) &&
        std::isfinite(state.alpha) && std::isfinite(state.dissipation) &&
        std::isfinite(state.equivalent_stress) && std::isfinite(state.thickness_strain))
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw found a non-finite committed "
        << "layer diagnostic (the layer state is not representable)." << std::endl;
    KRATOS_ERROR_IF(state.dissipation < 0.0)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a non-negative committed "
        << "layer plastic dissipation; got " << state.dissipation << " MPa." << std::endl;
    return state;
}

double ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::VonMises(
    const LayerStress& rStress) const
{
    const double mean = 0.5 * (rStress[0] + rStress[1]);
    const double deviator = 0.5 * (rStress[0] - rStress[1]);
    const double shear = std::hypot(rStress[2], std::hypot(rStress[3], rStress[4]));
    return std::hypot(mean, std::sqrt(3.0) * std::hypot(deviator, shear));
}

double ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::ElasticEnergyDensity(
    const LayerStress& rStress) const
{
    const double shear_modulus = mYoungModulus / (2.0 * (1.0 + mPoissonRatio));
    const double normal = rStress[0] * (rStress[0] - mPoissonRatio * rStress[1]) +
        rStress[1] * (rStress[1] - mPoissonRatio * rStress[0]);
    const double shear = rStress[2] * rStress[2] + rStress[3] * rStress[3] +
        rStress[4] * rStress[4];
    return 0.5 * (normal / mYoungModulus + shear / shear_modulus);
}

ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::LayerStrain
ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::LayerStrainAt(
    IndexType Layer, const SectionStrain& rStrain) const
{
    const double z = mLayerCoordinates[Layer];
    const double profile = mLayerProfile[Layer];
    return {rStrain[0] + z * rStrain[3],
            rStrain[1] + z * rStrain[4],
            rStrain[2] + z * rStrain[5],
            profile * rStrain[6],
            profile * rStrain[7]};
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::RequireProvidedStrain(
    Parameters& rValues, const char* pContext) const
{
    KRATOS_ERROR_IF_NOT(rValues.GetOptions().Is(USE_ELEMENT_PROVIDED_STRAIN))
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw cannot reconstruct the "
        << "generalized section strain from a deformation gradient, shape functions or a "
        << "three-dimensional point history; " << pContext
        << " requires USE_ELEMENT_PROVIDED_STRAIN with the eight-component strain "
        << "[exx, eyy, gxy, kxx, kyy, kxy, gyz, gxz]." << std::endl;
}

ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::SectionStrain
ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::ReadSectionStrain(Parameters& rValues) const
{
    KRATOS_ERROR_IF_NOT(rValues.IsSetStrainVector())
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a strain vector in the "
        << "constitutive-law parameters." << std::endl;
    const Vector& r_target = rValues.GetStrainVector();
    KRATOS_ERROR_IF(r_target.size() != SectionSize)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires an eight-component "
        << "generalized strain [exx, eyy, gxy, kxx, kyy, kxy, gyz, gxz]; got " << r_target.size()
        << " components." << std::endl;
    SectionStrain strain;
    for (SizeType i = 0; i < SectionSize; ++i) {
        strain[i] = r_target[i];
    }
    KRATOS_ERROR_IF_NOT(AllFinite(strain))
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires finite generalized "
        << "strain components." << std::endl;
    return strain;
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::EvaluateLayers(Parameters& rValues,
    const SectionStrain& rStrain, bool Stress, bool Tangent, std::vector<LayerStress>& rStress,
    std::vector<LayerTangent>& rTangent)
{
    const auto& r_geometry = rValues.GetElementGeometry();
    const auto& r_process_info = rValues.GetProcessInfo();
    ConstitutiveLaw::Parameters layer_values(r_geometry, *mpLayerProperties, r_process_info);
    Flags& r_layer_options = layer_values.GetOptions();
    r_layer_options.Set(USE_ELEMENT_PROVIDED_STRAIN, true);
    // The inner law always returns its retained stress; a tangent-only section
    // response still needs the state the consistent tangent is built from.
    r_layer_options.Set(COMPUTE_STRESS, true);
    r_layer_options.Set(COMPUTE_CONSTITUTIVE_TENSOR, Tangent);

    Vector strain(LayerSize, 0.0);
    Vector stress(LayerSize, 0.0);
    Matrix tangent(LayerSize, LayerSize, 0.0);
    for (IndexType i = 0; i < mThicknessPoints; ++i) {
        const LayerStrain layer_strain = LayerStrainAt(i, rStrain);
        for (SizeType k = 0; k < LayerSize; ++k) {
            strain[k] = layer_strain[k];
        }
        layer_values.SetStrainVector(strain);
        layer_values.SetStressVector(stress);
        layer_values.SetConstitutiveMatrix(tangent);
        mCommitted.layers[i]->CalculateMaterialResponseCauchy(layer_values);

        KRATOS_ERROR_IF_NOT(stress.size() == LayerSize && AllFinite(stress))
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw received a non-finite "
            << "five-component layer stress at thickness point " << i << " (z = "
            << mLayerCoordinates[i] << " mm)." << std::endl;
        std::copy(stress.begin(), stress.end(), rStress[i].begin());
        if (Tangent) {
            KRATOS_ERROR_IF_NOT(tangent.size1() == LayerSize && tangent.size2() == LayerSize &&
                MatrixIsFinite(tangent))
                << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw received a non-finite "
                << "five-component layer tangent at thickness point " << i << "." << std::endl;
            for (SizeType k = 0; k < LayerSize; ++k) {
                for (SizeType l = 0; l < LayerSize; ++l) {
                    rTangent[i][k][l] = tangent(k, l);
                }
            }
        }
    }
    (void)Stress;
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::AssembleSection(
    const std::vector<LayerStress>& rStress, const std::vector<LayerTangent>& rTangent,
    bool HasTangent, SectionResultant& rResultant, SectionTangent& rSectionTangent) const
{
    SectionResultant resultant{};
    SectionTangent tangent{};
    for (IndexType i = 0; i < mThicknessPoints; ++i) {
        const double weight = mLayerWeights[i];
        const double z = mLayerCoordinates[i];
        const double profile = mLayerProfile[i];
        const auto& r_stress = rStress[i];

        resultant[0] += weight * r_stress[0];
        resultant[1] += weight * r_stress[1];
        resultant[2] += weight * r_stress[2];
        resultant[3] += weight * z * r_stress[0];
        resultant[4] += weight * z * r_stress[1];
        resultant[5] += weight * z * r_stress[2];
        resultant[6] += weight * profile * r_stress[3];
        resultant[7] += weight * profile * r_stress[4];

        if (HasTangent) {
            const auto& r_layer = rTangent[i];
            const double wm = weight;
            const double wb = weight * z;
            const double wbb = weight * z * z;
            const double ws = weight * profile;
            const double wbs = weight * z * profile;
            const double wss = weight * profile * profile;
            for (SizeType a = 0; a < 3; ++a) {
                for (SizeType b = 0; b < 3; ++b) {
                    const double c = r_layer[a][b];
                    tangent[a][b] += wm * c;
                    tangent[a][3 + b] += wb * c;
                    tangent[3 + a][b] += wb * c;
                    tangent[3 + a][3 + b] += wbb * c;
                }
                tangent[a][6] += ws * r_layer[a][3];
                tangent[a][7] += ws * r_layer[a][4];
                tangent[3 + a][6] += wbs * r_layer[a][3];
                tangent[3 + a][7] += wbs * r_layer[a][4];
                tangent[6][a] += ws * r_layer[3][a];
                tangent[7][a] += ws * r_layer[4][a];
                tangent[6][3 + a] += wbs * r_layer[3][a];
                tangent[7][3 + a] += wbs * r_layer[4][a];
            }
            for (SizeType k = 3; k < LayerSize; ++k) {
                for (SizeType l = 3; l < LayerSize; ++l) {
                    tangent[k + 3][l + 3] += wss * r_layer[k][l];
                }
            }
        }
    }
    KRATOS_ERROR_IF_NOT(AllFinite(resultant))
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw produced a non-finite generalized "
        << "resultant." << std::endl;
    rResultant = resultant;
    rSectionTangent = tangent;
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::SectionDiagnostics(State& rState) const
{
    SectionResultant resultant{};
    SectionTangent unused{};
    std::vector<LayerStress> stress(rState.layer_states.size());
    for (SizeType i = 0; i < rState.layer_states.size(); ++i) {
        stress[i] = rState.layer_states[i].stress;
    }
    std::vector<LayerTangent> tangent;
    AssembleSection(stress, tangent, false, resultant, unused);

    DirectShear direct{};
    double energy = 0.0;
    double dissipation = 0.0;
    double thickness_strain = 0.0;
    for (IndexType i = 0; i < mThicknessPoints; ++i) {
        const double weight = mLayerWeights[i];
        direct[0] += weight * rState.layer_states[i].stress[3];
        direct[1] += weight * rState.layer_states[i].stress[4];
        energy += weight * ElasticEnergyDensity(rState.layer_states[i].stress);
        dissipation += weight * rState.layer_states[i].dissipation;
        thickness_strain += weight * rState.layer_states[i].thickness_strain;
    }
    rState.resultant = resultant;
    rState.direct_shear = direct;
    rState.elastic_energy = energy;
    rState.plastic_dissipation = dissipation;
    rState.thickness_strain_mean = thickness_strain / mThickness;
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::ValidateCommittedState(
    const State& rState) const
{
    KRATOS_ERROR_IF(rState.layers.size() != mThicknessPoints ||
        rState.layer_states.size() != mThicknessPoints)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires " << mThicknessPoints
        << " layer laws and layer states; got " << rState.layers.size() << " and "
        << rState.layer_states.size() << "." << std::endl;
    KRATOS_ERROR_IF_NOT(AllFinite(rState.strain) && AllFinite(rState.resultant) &&
        AllFinite(rState.direct_shear) && std::isfinite(rState.elastic_energy) &&
        std::isfinite(rState.plastic_dissipation) &&
        std::isfinite(rState.thickness_strain_mean))
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a fully finite committed "
        << "section state." << std::endl;
    KRATOS_ERROR_IF(rState.plastic_dissipation < 0.0)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a non-negative committed "
        << "section plastic dissipation; got " << rState.plastic_dissipation << " N/mm." << std::endl;
    for (const auto& r_layer : rState.layer_states) {
        KRATOS_ERROR_IF_NOT(AllFinite(r_layer.stress) && AllFinite(r_layer.plastic) &&
            std::isfinite(r_layer.alpha) && std::isfinite(r_layer.dissipation) &&
            std::isfinite(r_layer.equivalent_stress) &&
            std::isfinite(r_layer.thickness_strain))
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires fully finite "
            << "committed layer diagnostics." << std::endl;
        KRATOS_ERROR_IF(r_layer.dissipation < 0.0)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a non-negative "
            << "committed layer plastic dissipation." << std::endl;
    }
}

ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::State
ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::BuildCandidateState(
    Parameters& rValues, const SectionStrain& rStrain) const
{
    State candidate;
    candidate.strain = rStrain;
    candidate.layers.reserve(mThicknessPoints);
    candidate.layer_states.reserve(mThicknessPoints);

    const auto& r_geometry = rValues.GetElementGeometry();
    const auto& r_process_info = rValues.GetProcessInfo();
    ConstitutiveLaw::Parameters layer_values(r_geometry, *mpLayerProperties, r_process_info);
    Flags& r_layer_options = layer_values.GetOptions();
    r_layer_options.Set(USE_ELEMENT_PROVIDED_STRAIN, true);
    r_layer_options.Set(COMPUTE_STRESS, true);
    r_layer_options.Set(COMPUTE_CONSTITUTIVE_TENSOR, false);

    Vector strain(LayerSize, 0.0);
    Vector stress(LayerSize, 0.0);
    Matrix tangent(LayerSize, LayerSize, 0.0);
    for (IndexType i = 0; i < mThicknessPoints; ++i) {
        // Candidate layer: a private copy of the committed inner-law instance.
        // Any failure below destroys the candidate and leaves the committed
        // section state untouched.
        ConstitutiveLaw::Pointer p_candidate = mCommitted.layers[i]->Clone();
        KRATOS_ERROR_IF(p_candidate == nullptr)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw could not clone the committed "
            << "layer law at thickness point " << i << " for atomic finalization." << std::endl;

        const LayerStrain layer_strain = LayerStrainAt(i, rStrain);
        for (SizeType k = 0; k < LayerSize; ++k) {
            strain[k] = layer_strain[k];
        }
        layer_values.SetStrainVector(strain);
        layer_values.SetStressVector(stress);
        layer_values.SetConstitutiveMatrix(tangent);
        p_candidate->FinalizeMaterialResponseCauchy(layer_values);

        candidate.layer_states.push_back(ReadLayerState(*p_candidate));
        candidate.layers.push_back(p_candidate);
    }
    candidate.increments = mCommitted.increments + 1;
    SectionDiagnostics(candidate);
    return candidate;
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::CalculateMaterialResponseCauchy(
    Parameters& rValues)
{
    const Flags& r_flags = rValues.GetOptions();
    const bool compute_stress = r_flags.Is(COMPUTE_STRESS);
    const bool compute_tangent = r_flags.Is(COMPUTE_CONSTITUTIVE_TENSOR);
    if (!compute_stress && !compute_tangent) {
        return; // Neither output requested: skip the inner integration entirely.
    }
    KRATOS_ERROR_IF_NOT(mConfigured)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw is not initialized; call "
        << "InitializeMaterial with the parent section Properties before requesting a response."
        << std::endl;
    RequireProvidedStrain(rValues, "a section constitutive response");
    const SectionStrain strain = ReadSectionStrain(rValues);
    if (compute_stress) {
        KRATOS_ERROR_IF_NOT(rValues.IsSetStressVector())
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a stress vector "
            << "buffer for COMPUTE_STRESS." << std::endl;
    }
    if (compute_tangent) {
        KRATOS_ERROR_IF_NOT(rValues.IsSetConstitutiveMatrix())
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a constitutive matrix "
            << "buffer for COMPUTE_CONSTITUTIVE_TENSOR." << std::endl;
    }

    std::vector<LayerStress> layer_stress(mThicknessPoints);
    std::vector<LayerTangent> layer_tangent(compute_tangent ? mThicknessPoints : 0);
    EvaluateLayers(rValues, strain, compute_stress, compute_tangent, layer_stress, layer_tangent);
    SectionResultant resultant{};
    SectionTangent tangent{};
    AssembleSection(layer_stress, layer_tangent, compute_tangent, resultant, tangent);

    if (compute_stress) {
        Vector& r_output = rValues.GetStressVector();
        if (r_output.size() != SectionSize) {
            r_output.resize(SectionSize, false);
        }
        for (SizeType i = 0; i < SectionSize; ++i) {
            r_output[i] = resultant[i];
        }
    }
    if (compute_tangent) {
        Matrix& r_output = rValues.GetConstitutiveMatrix();
        if (r_output.size1() != SectionSize || r_output.size2() != SectionSize) {
            r_output.resize(SectionSize, SectionSize, false);
        }
        for (SizeType i = 0; i < SectionSize; ++i) {
            for (SizeType j = 0; j < SectionSize; ++j) {
                r_output(i, j) = tangent[i][j];
            }
        }
    }
}

// The infinitesimal stress-measure aliases return the same generalized section
// resultants; no finite-deformation transformation is applied.
void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::CalculateMaterialResponsePK1(
    Parameters& rValues)
{
    CalculateMaterialResponseCauchy(rValues);
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::CalculateMaterialResponsePK2(
    Parameters& rValues)
{
    CalculateMaterialResponseCauchy(rValues);
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::CalculateMaterialResponseKirchhoff(
    Parameters& rValues)
{
    CalculateMaterialResponseCauchy(rValues);
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::FinalizeMaterialResponseCauchy(
    Parameters& rValues)
{
    KRATOS_ERROR_IF_NOT(mConfigured)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw is not initialized; call "
        << "InitializeMaterial with the parent section Properties before finalizing a response."
        << std::endl;
    RequireProvidedStrain(rValues, "section finalization");
    const SectionStrain target = ReadSectionStrain(rValues);

    State candidate = BuildCandidateState(rValues, target);
    ValidateCommittedState(candidate);
    // Single nonthrowing move: the committed section state, including every
    // layer law, is replaced only after the whole candidate succeeded.
    mCommitted = std::move(candidate);
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::FinalizeMaterialResponsePK1(
    Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::FinalizeMaterialResponsePK2(
    Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::FinalizeMaterialResponseKirchhoff(
    Parameters& rValues)
{
    FinalizeMaterialResponseCauchy(rValues);
}

bool ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::Has(const Variable<int>& rVariable)
{
    return rVariable == SHELL_CL_SECTION_THICKNESS_POINTS;
}

bool ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::Has(const Variable<double>& rVariable)
{
    return rVariable == THICKNESS || rVariable == DENSITY ||
        rVariable == SHELL_CL_SECTION_ELASTIC_ENERGY ||
        rVariable == SHELL_CL_SECTION_PLASTIC_DISSIPATION ||
        rVariable == SHELL_CL_SECTION_THICKNESS_STRAIN_MEAN ||
        rVariable == SHELL_CL_SECTION_TOP_VON_MISES_STRESS ||
        rVariable == SHELL_CL_SECTION_MIDDLE_VON_MISES_STRESS ||
        rVariable == SHELL_CL_SECTION_BOTTOM_VON_MISES_STRESS;
}

bool ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::Has(const Variable<Vector>& rVariable)
{
    return rVariable == CAUCHY_STRESS_VECTOR ||
        rVariable == SHELL_CL_SECTION_STRAIN ||
        rVariable == SHELL_CL_SECTION_RESULTANT ||
        rVariable == SHELL_CL_SECTION_DIRECT_SHEAR_RESULTANT ||
        rVariable == SHELL_CL_SECTION_LAYER_COORDINATE ||
        rVariable == SHELL_CL_SECTION_LAYER_WEIGHT ||
        rVariable == SHELL_CL_SECTION_LAYER_PROFILE ||
        rVariable == SHELL_CL_SECTION_LAYER_EQUIVALENT_PLASTIC_STRAIN ||
        rVariable == SHELL_CL_SECTION_LAYER_PLASTIC_DISSIPATION ||
        rVariable == SHELL_CL_SECTION_LAYER_THICKNESS_STRAIN;
}

bool ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::Has(const Variable<Matrix>& rVariable)
{
    return rVariable == SHELL_CL_SECTION_LAYER_STRESS ||
        rVariable == SHELL_CL_SECTION_LAYER_PLASTIC_STRAIN;
}

int& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::IntValue(
    const Variable<int>& rVariable, int& rValue, const State& rState)
{
    if (rVariable == SHELL_CL_SECTION_THICKNESS_POINTS) {
        rValue = static_cast<int>(rState.layer_states.size());
    }
    return rValue;
}

double& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::ScalarValue(
    const Variable<double>& rVariable, double& rValue, const State& rState, IndexType Points)
{
    if (rVariable == SHELL_CL_SECTION_ELASTIC_ENERGY) {
        rValue = rState.elastic_energy;
    } else if (rVariable == SHELL_CL_SECTION_PLASTIC_DISSIPATION) {
        rValue = rState.plastic_dissipation;
    } else if (rVariable == SHELL_CL_SECTION_THICKNESS_STRAIN_MEAN) {
        rValue = rState.thickness_strain_mean;
    } else {
        IndexType index = 0;
        if (rVariable == SHELL_CL_SECTION_MIDDLE_VON_MISES_STRESS) {
            index = (Points - 1) / 2;
        } else if (rVariable == SHELL_CL_SECTION_BOTTOM_VON_MISES_STRESS) {
            index = Points - 1;
        }
        rValue = rState.layer_states[index].equivalent_stress;
    }
    return rValue;
}

Vector& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::VectorValue(
    const Variable<Vector>& rVariable, Vector& rValue, const State& rState)
{
    if (rVariable == SHELL_CL_SECTION_STRAIN) {
        if (rValue.size() != SectionSize) {
            rValue.resize(SectionSize, false);
        }
        for (SizeType i = 0; i < SectionSize; ++i) {
            rValue[i] = rState.strain[i];
        }
    } else if (rVariable == CAUCHY_STRESS_VECTOR || rVariable == SHELL_CL_SECTION_RESULTANT) {
        if (rValue.size() != SectionSize) {
            rValue.resize(SectionSize, false);
        }
        for (SizeType i = 0; i < SectionSize; ++i) {
            rValue[i] = rState.resultant[i];
        }
    } else if (rVariable == SHELL_CL_SECTION_DIRECT_SHEAR_RESULTANT) {
        if (rValue.size() != 2) {
            rValue.resize(2, false);
        }
        rValue[0] = rState.direct_shear[0];
        rValue[1] = rState.direct_shear[1];
    } else {
        const SizeType layers = rState.layer_states.size();
        if (rValue.size() != layers) {
            rValue.resize(layers, false);
        }
        for (SizeType i = 0; i < layers; ++i) {
            if (rVariable == SHELL_CL_SECTION_LAYER_EQUIVALENT_PLASTIC_STRAIN) {
                rValue[i] = rState.layer_states[i].alpha;
            } else if (rVariable == SHELL_CL_SECTION_LAYER_PLASTIC_DISSIPATION) {
                rValue[i] = rState.layer_states[i].dissipation;
            } else if (rVariable == SHELL_CL_SECTION_LAYER_THICKNESS_STRAIN) {
                rValue[i] = rState.layer_states[i].thickness_strain;
            } else {
                rValue[i] = 0.0; // configuration vectors are filled by the caller
            }
        }
    }
    return rValue;
}

Matrix& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::MatrixValue(
    const Variable<Matrix>& rVariable, Matrix& rValue, const State& rState)
{
    const SizeType layers = rState.layer_states.size();
    const SizeType columns = rVariable == SHELL_CL_SECTION_LAYER_STRESS ? LayerSize : 6;
    if (rValue.size1() != layers || rValue.size2() != columns) {
        rValue.resize(layers, columns, false);
    }
    for (SizeType i = 0; i < layers; ++i) {
        if (rVariable == SHELL_CL_SECTION_LAYER_STRESS) {
            for (SizeType k = 0; k < LayerSize; ++k) {
                rValue(i, k) = rState.layer_states[i].stress[k];
            }
        } else {
            for (SizeType k = 0; k < 6; ++k) {
                rValue(i, k) = rState.layer_states[i].plastic[k];
            }
        }
    }
    return rValue;
}

int& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::GetValue(
    const Variable<int>& rVariable, int& rValue)
{
    if (!Has(rVariable)) {
        return ConstitutiveLaw::GetValue(rVariable, rValue);
    }
    KRATOS_ERROR_IF_NOT(mConfigured)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw: committed section diagnostics "
        << "require InitializeMaterial." << std::endl;
    return IntValue(rVariable, rValue, mCommitted);
}

double& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::GetValue(
    const Variable<double>& rVariable, double& rValue)
{
    if (!Has(rVariable)) {
        return ConstitutiveLaw::GetValue(rVariable, rValue);
    }
    if (rVariable == THICKNESS) {
        KRATOS_ERROR_IF_NOT(mConfigured)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw: THICKNESS is available after "
            << "InitializeMaterial." << std::endl;
        rValue = mThickness;
        return rValue;
    }
    if (rVariable == DENSITY) {
        KRATOS_ERROR_IF_NOT(mHasDensity)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw: neither the parent section "
            << "Properties nor the homogeneous material sub-property defines DENSITY, and the shell "
            << "element requires a density for mass and body load. Supply DENSITY on the parent "
            << "section or on the homogeneous material sub-property." << std::endl;
        rValue = mDensity;
        return rValue;
    }
    KRATOS_ERROR_IF_NOT(mConfigured)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw: committed section diagnostics "
        << "require InitializeMaterial." << std::endl;
    return ScalarValue(rVariable, rValue, mCommitted, mThicknessPoints);
}

Vector& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::GetValue(
    const Variable<Vector>& rVariable, Vector& rValue)
{
    if (!Has(rVariable)) {
        return ConstitutiveLaw::GetValue(rVariable, rValue);
    }
    KRATOS_ERROR_IF_NOT(mConfigured)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw: committed section diagnostics "
        << "require InitializeMaterial." << std::endl;
    if (rVariable == SHELL_CL_SECTION_LAYER_COORDINATE) {
        if (rValue.size() != static_cast<SizeType>(mThicknessPoints)) {
            rValue.resize(mThicknessPoints, false);
        }
        for (IndexType i = 0; i < mThicknessPoints; ++i) {
            rValue[i] = mLayerCoordinates[i];
        }
        return rValue;
    }
    if (rVariable == SHELL_CL_SECTION_LAYER_WEIGHT) {
        if (rValue.size() != static_cast<SizeType>(mThicknessPoints)) {
            rValue.resize(mThicknessPoints, false);
        }
        for (IndexType i = 0; i < mThicknessPoints; ++i) {
            rValue[i] = mLayerWeights[i];
        }
        return rValue;
    }
    if (rVariable == SHELL_CL_SECTION_LAYER_PROFILE) {
        if (rValue.size() != static_cast<SizeType>(mThicknessPoints)) {
            rValue.resize(mThicknessPoints, false);
        }
        for (IndexType i = 0; i < mThicknessPoints; ++i) {
            rValue[i] = mLayerProfile[i];
        }
        return rValue;
    }
    return VectorValue(rVariable, rValue, mCommitted);
}

Matrix& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::GetValue(
    const Variable<Matrix>& rVariable, Matrix& rValue)
{
    if (!Has(rVariable)) {
        return ConstitutiveLaw::GetValue(rVariable, rValue);
    }
    KRATOS_ERROR_IF_NOT(mConfigured)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw: committed section diagnostics "
        << "require InitializeMaterial." << std::endl;
    return MatrixValue(rVariable, rValue, mCommitted);
}

int& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::CalculateValue(
    Parameters& rValues, const Variable<int>& rVariable, int& rValue)
{
    if (!Has(rVariable)) {
        return ConstitutiveLaw::CalculateValue(rValues, rVariable, rValue);
    }
    KRATOS_ERROR_IF_NOT(mConfigured)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw: trial section diagnostics "
        << "require InitializeMaterial." << std::endl;
    return IntValue(rVariable, rValue, mCommitted);
}

double& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::CalculateValue(
    Parameters& rValues, const Variable<double>& rVariable, double& rValue)
{
    if (!Has(rVariable)) {
        return ConstitutiveLaw::CalculateValue(rValues, rVariable, rValue);
    }
    KRATOS_ERROR_IF_NOT(mConfigured)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw: trial section diagnostics "
        << "require InitializeMaterial." << std::endl;
    if (rVariable == THICKNESS || rVariable == DENSITY) {
        return GetValue(rVariable, rValue);
    }
    const SectionStrain strain = ReadSectionStrain(rValues);
    const State trial = BuildTrialState(rValues, strain);
    return ScalarValue(rVariable, rValue, trial, mThicknessPoints);
}

Vector& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::CalculateValue(
    Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue)
{
    if (!Has(rVariable)) {
        return ConstitutiveLaw::CalculateValue(rValues, rVariable, rValue);
    }
    KRATOS_ERROR_IF_NOT(mConfigured)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw: trial section diagnostics "
        << "require InitializeMaterial." << std::endl;
    if (rVariable == SHELL_CL_SECTION_LAYER_COORDINATE ||
        rVariable == SHELL_CL_SECTION_LAYER_WEIGHT ||
        rVariable == SHELL_CL_SECTION_LAYER_PROFILE) {
        return GetValue(rVariable, rValue);
    }
    const SectionStrain strain = ReadSectionStrain(rValues);
    const State trial = BuildTrialState(rValues, strain);
    return VectorValue(rVariable, rValue, trial);
}

Matrix& ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::CalculateValue(
    Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue)
{
    if (!Has(rVariable)) {
        return ConstitutiveLaw::CalculateValue(rValues, rVariable, rValue);
    }
    KRATOS_ERROR_IF_NOT(mConfigured)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw: trial section diagnostics "
        << "require InitializeMaterial." << std::endl;
    const SectionStrain strain = ReadSectionStrain(rValues);
    const State trial = BuildTrialState(rValues, strain);
    return MatrixValue(rVariable, rValue, trial);
}

ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::State
ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::BuildTrialState(
    Parameters& rValues, const SectionStrain& rStrain) const
{
    RequireProvidedStrain(rValues, "a trial section diagnostic");
    State trial;
    trial.strain = rStrain;
    trial.layer_states.reserve(mThicknessPoints);

    const auto& r_geometry = rValues.GetElementGeometry();
    const auto& r_process_info = rValues.GetProcessInfo();
    ConstitutiveLaw::Parameters layer_values(r_geometry, *mpLayerProperties, r_process_info);
    Flags& r_layer_options = layer_values.GetOptions();
    r_layer_options.Set(USE_ELEMENT_PROVIDED_STRAIN, true);
    r_layer_options.Set(COMPUTE_STRESS, true);
    r_layer_options.Set(COMPUTE_CONSTITUTIVE_TENSOR, false);

    Vector strain(LayerSize, 0.0);
    Vector stress(LayerSize, 0.0);
    Matrix tangent(LayerSize, LayerSize, 0.0);
    for (IndexType i = 0; i < mThicknessPoints; ++i) {
        const LayerStrain layer_strain = LayerStrainAt(i, rStrain);
        for (SizeType k = 0; k < LayerSize; ++k) {
            strain[k] = layer_strain[k];
        }
        layer_values.SetStrainVector(strain);
        layer_values.SetStressVector(stress);
        layer_values.SetConstitutiveMatrix(tangent);

        ConstitutiveLaw& r_layer = *mCommitted.layers[i];
        r_layer.CalculateMaterialResponseCauchy(layer_values);
        KRATOS_ERROR_IF_NOT(stress.size() == LayerSize && AllFinite(stress))
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw received a non-finite trial "
            << "layer stress at thickness point " << i << "." << std::endl;

        LayerState state;
        std::copy(stress.begin(), stress.end(), state.stress.begin());
        Matrix plastic;
        double alpha = 0.0;
        double dissipation = 0.0;
        int corrections = 0;
        r_layer.CalculateValue(layer_values, PLASTIC_STRAIN_TENSOR, plastic);
        r_layer.CalculateValue(layer_values, EQUIVALENT_PLASTIC_STRAIN, alpha);
        r_layer.CalculateValue(layer_values, PLASTIC_DISSIPATION, dissipation);
        r_layer.CalculateValue(layer_values, SHELL_CL_LOCAL_RETURN_ITERATIONS, corrections);
        KRATOS_ERROR_IF(plastic.size1() != 3 || plastic.size2() != 3)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw requires a 3x3 trial plastic "
            << "strain tensor from every layer law." << std::endl;
        state.plastic = {plastic(0, 0), plastic(1, 1), plastic(2, 2),
                         plastic(0, 1), plastic(1, 2), plastic(0, 2)};
        state.alpha = alpha;
        state.dissipation = dissipation;
        state.equivalent_stress = VonMises(state.stress);
        state.thickness_strain = state.plastic[2] -
            mPoissonRatio * (state.stress[0] + state.stress[1]) / mYoungModulus;
        state.corrections = corrections;
        KRATOS_ERROR_IF_NOT(AllFinite(state.stress) && AllFinite(state.plastic) &&
            std::isfinite(state.alpha) && std::isfinite(state.dissipation) &&
            std::isfinite(state.thickness_strain))
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw produced a non-finite trial "
            << "layer diagnostic." << std::endl;
        trial.layer_states.push_back(state);
    }
    SectionDiagnostics(trial);
    KRATOS_ERROR_IF_NOT(std::isfinite(trial.elastic_energy) &&
        std::isfinite(trial.plastic_dissipation) &&
        std::isfinite(trial.thickness_strain_mean))
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw produced a non-finite trial "
        << "section diagnostic." << std::endl;
    return trial;
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw);
    rSerializer.save("Configured", mConfigured);
    rSerializer.save("ReferenceThickness", mThickness);
    rSerializer.save("ThicknessPoints", static_cast<int>(mThicknessPoints));
    rSerializer.save("YoungModulus", mYoungModulus);
    rSerializer.save("PoissonRatio", mPoissonRatio);
    rSerializer.save("YieldStress", mYieldStress);
    rSerializer.save("HasDensity", mHasDensity);
    rSerializer.save("Density", mDensity);
    rSerializer.save("LayerCoordinates", mLayerCoordinates);
    rSerializer.save("LayerWeights", mLayerWeights);
    rSerializer.save("LayerProfile", mLayerProfile);
    rSerializer.save("LayerPrototype", mpLayerPrototype);

    rSerializer.save("CommittedStrain", mCommitted.strain);
    rSerializer.save("CommittedResultant", mCommitted.resultant);
    rSerializer.save("CommittedDirectShear", mCommitted.direct_shear);
    rSerializer.save("CommittedElasticEnergy", mCommitted.elastic_energy);
    rSerializer.save("CommittedPlasticDissipation", mCommitted.plastic_dissipation);
    rSerializer.save("CommittedThicknessStrainMean", mCommitted.thickness_strain_mean);
    rSerializer.save("CommittedIncrements", static_cast<int>(mCommitted.increments));
    rSerializer.save("CommittedLayerCount", static_cast<int>(mCommitted.layers.size()));
    for (IndexType i = 0; i < mCommitted.layers.size(); ++i) {
        const std::string suffix = std::to_string(i);
        rSerializer.save("CommittedLayerLaw" + suffix, mCommitted.layers[i]);
        const auto& r_state = mCommitted.layer_states[i];
        rSerializer.save("CommittedLayerStress" + suffix, r_state.stress);
        rSerializer.save("CommittedLayerPlastic" + suffix, r_state.plastic);
        rSerializer.save("CommittedLayerAlpha" + suffix, r_state.alpha);
        rSerializer.save("CommittedLayerDissipation" + suffix, r_state.dissipation);
        rSerializer.save("CommittedLayerEquivalentStress" + suffix, r_state.equivalent_stress);
        rSerializer.save("CommittedLayerThicknessStrain" + suffix, r_state.thickness_strain);
        rSerializer.save("CommittedLayerCorrections" + suffix, r_state.corrections);
    }
}

void ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw);
    bool configured = false;
    double thickness = 0.0;
    int points = 0;
    rSerializer.load("Configured", configured);
    rSerializer.load("ReferenceThickness", thickness);
    rSerializer.load("ThicknessPoints", points);
    rSerializer.load("YoungModulus", mYoungModulus);
    rSerializer.load("PoissonRatio", mPoissonRatio);
    rSerializer.load("YieldStress", mYieldStress);
    rSerializer.load("HasDensity", mHasDensity);
    rSerializer.load("Density", mDensity);
    rSerializer.load("LayerCoordinates", mLayerCoordinates);
    rSerializer.load("LayerWeights", mLayerWeights);
    rSerializer.load("LayerProfile", mLayerProfile);
    rSerializer.load("LayerPrototype", mpLayerPrototype);

    KRATOS_ERROR_IF(points < static_cast<int>(MinimumThicknessPoints) ||
        points > static_cast<int>(MaximumThicknessPoints) || points % 2 == 0)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw loaded an invalid thickness-point "
        << "count: " << points << "." << std::endl;
    KRATOS_ERROR_IF_NOT(std::isfinite(thickness) && thickness > 0.0)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw loaded an invalid reference "
        << "thickness: " << thickness << " mm." << std::endl;
    mThickness = thickness;
    mThicknessPoints = static_cast<IndexType>(points);

    KRATOS_ERROR_IF(mLayerCoordinates.size() != mThicknessPoints ||
        mLayerWeights.size() != mThicknessPoints ||
        mLayerProfile.size() != mThicknessPoints)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw loaded an inconsistent fixed "
        << "thickness configuration." << std::endl;
    double weight_sum = 0.0;
    double first_moment = 0.0;
    for (IndexType i = 0; i < mThicknessPoints; ++i) {
        KRATOS_ERROR_IF_NOT(std::isfinite(mLayerCoordinates[i]) &&
            std::isfinite(mLayerWeights[i]) && std::isfinite(mLayerProfile[i]))
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw loaded a non-finite fixed "
            << "thickness configuration." << std::endl;
        KRATOS_ERROR_IF_NOT(mLayerWeights[i] > 0.0)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw loaded a non-positive physical "
            << "quadrature weight." << std::endl;
        weight_sum += mLayerWeights[i];
        first_moment += mLayerWeights[i] * mLayerCoordinates[i];
    }
    KRATOS_ERROR_IF(std::abs(weight_sum - mThickness) > WeightTolerance * mThickness)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw loaded quadrature weights that do "
        << "not sum to the reference thickness." << std::endl;
    KRATOS_ERROR_IF(std::abs(first_moment) > FirstMomentTolerance * mThickness * mThickness)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw loaded a non-centered thickness "
        << "rule." << std::endl;

    mpLayerProperties = Kratos::make_shared<Properties>();
    mpLayerProperties->SetValue(YOUNG_MODULUS, mYoungModulus);
    mpLayerProperties->SetValue(POISSON_RATIO, mPoissonRatio);
    mpLayerProperties->SetValue(YIELD_STRESS, mYieldStress);
    if (mHasDensity) {
        mpLayerProperties->SetValue(DENSITY, mDensity);
    }
    KRATOS_ERROR_IF(mpLayerPrototype == nullptr)
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw loaded a null layer prototype."
        << std::endl;
    mpLayerProperties->SetValue(CONSTITUTIVE_LAW, mpLayerPrototype);

    mCommitted = State();
    State& r_state = mCommitted;
    rSerializer.load("CommittedStrain", r_state.strain);
    rSerializer.load("CommittedResultant", r_state.resultant);
    rSerializer.load("CommittedDirectShear", r_state.direct_shear);
    rSerializer.load("CommittedElasticEnergy", r_state.elastic_energy);
    rSerializer.load("CommittedPlasticDissipation", r_state.plastic_dissipation);
    rSerializer.load("CommittedThicknessStrainMean", r_state.thickness_strain_mean);
    int increments = 0;
    int layer_count = 0;
    rSerializer.load("CommittedIncrements", increments);
    rSerializer.load("CommittedLayerCount", layer_count);
    KRATOS_ERROR_IF(layer_count != static_cast<int>(mThicknessPoints))
        << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw loaded " << layer_count
        << " committed layers for " << mThicknessPoints << " thickness points." << std::endl;
    r_state.increments = static_cast<IndexType>(increments);
    r_state.layers.resize(mThicknessPoints);
    r_state.layer_states.resize(mThicknessPoints);
    for (IndexType i = 0; i < mThicknessPoints; ++i) {
        const std::string suffix = std::to_string(i);
        rSerializer.load("CommittedLayerLaw" + suffix, r_state.layers[i]);
        KRATOS_ERROR_IF(r_state.layers[i] == nullptr)
            << "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw loaded a null committed layer "
            << "law at thickness point " << i << "." << std::endl;
        auto& r_layer = r_state.layer_states[i];
        rSerializer.load("CommittedLayerStress" + suffix, r_layer.stress);
        rSerializer.load("CommittedLayerPlastic" + suffix, r_layer.plastic);
        rSerializer.load("CommittedLayerAlpha" + suffix, r_layer.alpha);
        rSerializer.load("CommittedLayerDissipation" + suffix, r_layer.dissipation);
        rSerializer.load("CommittedLayerEquivalentStress" + suffix, r_layer.equivalent_stress);
        rSerializer.load("CommittedLayerThicknessStrain" + suffix, r_layer.thickness_strain);
        rSerializer.load("CommittedLayerCorrections" + suffix, r_layer.corrections);
    }
    mConfigured = configured;
    if (mConfigured) {
        ValidateCommittedState(mCommitted);
    }
}

} // namespace Kratos
