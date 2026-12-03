#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "includes/constitutive_law.h"
#include "includes/properties.h"

namespace Kratos
{

/// Opt-in work-conjugate five-component shell section law.
///
/// The section advertises eight generalized strain components in the canonical
/// order [exx, eyy, gxy, kxx, kyy, kxy, gyz, gxz] and returns the dual
/// resultants [Nxx, Nyy, Nxy, Mxx, Myy, Mxy, Qyz, Qxz]. Each of the fixed
/// thickness points carries one independent PlaneStressJ2Projected5DLaw
/// instance. The layer map is
///
///   [exx + z*kxx, eyy + z*kyy, gxy + z*kxy, f(z)*gyz, f(z)*gxz],
///
/// with the fixed parabolic profile f(xi) = (5/4)(1 - xi^2) and xi = 2z/h. The
/// design has no element-size Stenberg factor and no separate elastic shear
/// spring. The reference thickness is fixed for the whole stateful run.
class KRATOS_API(SHELL_CONSTITUTIVE_LAWS_APPLICATION)
    ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw
    : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw);

    using BaseType = ConstitutiveLaw;
    using SizeType = std::size_t;
    using IndexType = std::size_t;

    /// Generalized strain, dual resultant and section tangent sizes.
    static constexpr SizeType SectionSize = 8;
    /// Five-component layer strain, stress and tangent size.
    static constexpr SizeType LayerSize = 5;
    /// Working space dimension advertised by the section.
    static constexpr SizeType SectionDimension = 3;
    /// Composite Simpson points of the design default.
    static constexpr IndexType DefaultThicknessPoints = 17;
    /// Smallest admissible composite Simpson count.
    static constexpr IndexType MinimumThicknessPoints = 3;
    /// Largest admissible count, bounding the thickness-point allocation.
    static constexpr IndexType MaximumThicknessPoints = 1001;
    /// Continuous parabolic normalization retained for every admissible count.
    static constexpr double ProfileNormalization = 5.0 / 4.0;

    using LayerStrain = std::array<double, LayerSize>;
    using LayerStress = std::array<double, LayerSize>;
    using LayerTangent = std::array<std::array<double, LayerSize>, LayerSize>;
    using PlasticTensor = std::array<double, 6>;
    using SectionStrain = std::array<double, SectionSize>;
    using SectionResultant = std::array<double, SectionSize>;
    using SectionTangent = std::array<std::array<double, SectionSize>, SectionSize>;
    using DirectShear = std::array<double, 2>;

    /// Fixed configuration read from the parent Properties and frozen by
    /// InitializeMaterial.
    struct Configuration
    {
        std::vector<double> coordinates;
        std::vector<double> weights;
        std::vector<double> profile;
        double thickness = 0.0;
        double young_modulus = 0.0;
        double poisson_ratio = 0.0;
        double yield_stress = 0.0;
        double density = 0.0;
        bool has_density = false;
        IndexType points = 0;
    };

    /// Committed diagnostics of one thickness point.
    struct LayerState
    {
        LayerStress stress{};    ///< MPa, order [xx, yy, xy, yz, xz]
        PlasticTensor plastic{}; ///< true tensor entries [xx, yy, zz, xy, yz, xz]
        double alpha = 0.0;                ///< equivalent plastic strain
        double dissipation = 0.0;          ///< MPa, accumulated plastic dissipation
        double equivalent_stress = 0.0;    ///< MPa, von Mises stress
        double thickness_strain = 0.0;     ///< reconstructed total thickness strain
        int corrections = 0;               ///< consistency corrections of the commit
    };

    /// Complete committed section state, including the owned layer laws.
    struct State
    {
        std::vector<ConstitutiveLaw::Pointer> layers;
        std::vector<LayerState> layer_states;
        SectionStrain strain{};
        SectionResultant resultant{};
        DirectShear direct_shear{};
        double elastic_energy = 0.0;        ///< N/mm, recoverable energy per area
        double plastic_dissipation = 0.0;   ///< N/mm, accumulated dissipation per area
        double thickness_strain_mean = 0.0; ///< thickness-weighted mean epsilon_zz
        IndexType increments = 0;
    };

    ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw() = default;
    ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw(
        const ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw& rOther);
    ~ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw() override = default;

    ConstitutiveLaw::Pointer Clone() const override;

    SizeType WorkingSpaceDimension() override { return SectionDimension; }
    SizeType GetStrainSize() const override { return SectionSize; }
    StrainMeasure GetStrainMeasure() override { return StrainMeasure_Infinitesimal; }
    StressMeasure GetStressMeasure() override { return StressMeasure_Cauchy; }
    bool IsIncremental() override { return true; }
    void GetLawFeatures(Features& rFeatures) override;
    std::string Info() const override
    {
        return "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw";
    }

    bool RequiresInitializeMaterialResponse() override { return false; }
    bool RequiresFinalizeMaterialResponse() override { return true; }

    void InitializeMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void CalculateMaterialResponseCauchy(Parameters& rValues) override;
    void CalculateMaterialResponsePK1(Parameters& rValues) override;
    void CalculateMaterialResponsePK2(Parameters& rValues) override;
    void CalculateMaterialResponseKirchhoff(Parameters& rValues) override;
    void FinalizeMaterialResponseCauchy(Parameters& rValues) override;
    void FinalizeMaterialResponsePK1(Parameters& rValues) override;
    void FinalizeMaterialResponsePK2(Parameters& rValues) override;
    void FinalizeMaterialResponseKirchhoff(Parameters& rValues) override;

    using ConstitutiveLaw::CalculateValue;
    using ConstitutiveLaw::GetValue;
    using ConstitutiveLaw::Has;

    bool Has(const Variable<int>& rVariable) override;
    bool Has(const Variable<double>& rVariable) override;
    bool Has(const Variable<Vector>& rVariable) override;
    bool Has(const Variable<Matrix>& rVariable) override;

    int& GetValue(const Variable<int>& rVariable, int& rValue) override;
    double& GetValue(const Variable<double>& rVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rVariable, Vector& rValue) override;
    Matrix& GetValue(const Variable<Matrix>& rVariable, Matrix& rValue) override;

    int& CalculateValue(Parameters& rValues, const Variable<int>& rVariable, int& rValue) override;
    double& CalculateValue(Parameters& rValues, const Variable<double>& rVariable, double& rValue) override;
    Vector& CalculateValue(Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue) override;
    Matrix& CalculateValue(Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue) override;

    /// Inspection of the fixed configuration. Verification drivers use it; the
    /// element path only needs the constitutive-law interface.
    const std::vector<double>& GetLayerCoordinates() const { return mLayerCoordinates; }
    const std::vector<double>& GetLayerWeights() const { return mLayerWeights; }
    const std::vector<double>& GetLayerProfile() const { return mLayerProfile; }
    double GetReferenceThickness() const { return mThickness; }
    IndexType GetThicknessPoints() const { return mThicknessPoints; }
    bool IsConfigured() const { return mConfigured; }

    /// Committed section state, including one owned law per thickness point.
    const State& GetCommittedState() const { return mCommitted; }

private:
    /// Configuration frozen by InitializeMaterial.
    std::vector<double> mLayerCoordinates;
    std::vector<double> mLayerWeights;
    std::vector<double> mLayerProfile;
    double mThickness = 0.0;
    IndexType mThicknessPoints = 0;
    double mYoungModulus = 0.0;
    double mPoissonRatio = 0.0;
    double mYieldStress = 0.0;
    double mDensity = 0.0;
    bool mHasDensity = false;
    bool mConfigured = false;

    /// Independent prototypes: the homogeneous sub-property copy used for every
    /// inner call and the five-component law cloned once per thickness point.
    Properties::Pointer mpLayerProperties;
    ConstitutiveLaw::Pointer mpLayerPrototype;

    State mCommitted;

    void CheckInitialState() const;
    static Configuration ReadConfiguration(const Properties& rProperties);
    void BuildLayerLaws(const GeometryType& rGeometry, const Vector& rShapeFunctionsValues);
    LayerState ReadLayerState(ConstitutiveLaw& rLayer) const;
    void ValidateCommittedState(const State& rState) const;

    LayerStrain LayerStrainAt(IndexType Layer, const SectionStrain& rStrain) const;
    void EvaluateLayers(Parameters& rValues, const SectionStrain& rStrain, bool Stress, bool Tangent,
        std::vector<LayerStress>& rStress, std::vector<LayerTangent>& rTangent);
    void AssembleSection(
        const std::vector<LayerStress>& rStress,
        const std::vector<LayerTangent>& rTangent,
        bool HasTangent,
        SectionResultant& rResultant,
        SectionTangent& rTangentOut) const;
    void SectionDiagnostics(State& rCandidate) const;
    State BuildCandidateState(Parameters& rValues, const SectionStrain& rStrain) const;
    State BuildTrialState(Parameters& rValues, const SectionStrain& rStrain) const;
    void RequireProvidedStrain(Parameters& rValues, const char* rContext) const;
    SectionStrain ReadSectionStrain(Parameters& rValues) const;

    double ElasticEnergyDensity(const LayerStress& rStress) const;
    double VonMises(const LayerStress& rStress) const;
    static double& ScalarValue(const Variable<double>& rVariable, double& rValue, const State& rState,
        IndexType Points);
    static int& IntValue(const Variable<int>& rVariable, int& rValue, const State& rState);
    static Vector& VectorValue(const Variable<Vector>& rVariable, Vector& rValue, const State& rState);
    static Matrix& MatrixValue(const Variable<Matrix>& rVariable, Matrix& rValue, const State& rState);

    friend class Serializer;
    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
