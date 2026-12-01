#pragma once

#include <array>
#include <cstddef>

#include "includes/constitutive_law.h"

namespace Kratos
{

/**
 * @brief Narrow small-strain true-plane-stress J2 elastoplastic law.
 *
 * Public strain ordering is [eps_xx, eps_yy, gamma_xy]. Internal tensors use
 * [xx, yy, zz, xy, yz, xz] with true tensor shear components. The material
 * update is a closed-form backward-Euler 3-D radial return; plane stress is
 * enforced by a safeguarded scalar solve for epsilon_zz. State is committed
 * only from FinalizeMaterialResponse*.
 */
class KRATOS_API(SHELL_CONSTITUTIVE_LAWS_APPLICATION) PlaneStressJ2ElastoPlasticLaw
    : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(PlaneStressJ2ElastoPlasticLaw);

    using BaseType = ConstitutiveLaw;
    using SizeType = std::size_t;
    using Tensor = std::array<double, 6>;
    using PublicVector = std::array<double, 3>;
    using Tangent3 = std::array<std::array<double, 3>, 3>;

    static constexpr double LocalTolerance = 1.0e-8;
    static constexpr int MaximumPlaneStressIterations = 25;
    static constexpr int MaximumBracketExpansions = 20;
    static constexpr int MaximumBracketIterations = 64;
    static constexpr int MaximumLocalSubstepDepth = 8;

    PlaneStressJ2ElastoPlasticLaw() = default;
    PlaneStressJ2ElastoPlasticLaw(
        const PlaneStressJ2ElastoPlasticLaw& rOther) = default;
    ~PlaneStressJ2ElastoPlasticLaw() override = default;

    ConstitutiveLaw::Pointer Clone() const override;

    SizeType WorkingSpaceDimension() override
    {
        return 2;
    }

    SizeType GetStrainSize() const override
    {
        return 3;
    }

    StressMeasure GetStressMeasure() override
    {
        return StressMeasure_Cauchy;
    }

    bool IsIncremental() override
    {
        return true;
    }

    bool RequiresInitializeMaterialResponse() override
    {
        return false;
    }

    bool RequiresFinalizeMaterialResponse() override
    {
        return true;
    }

    void GetLawFeatures(Features& rFeatures) override;

    void InitializeMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    void CalculateMaterialResponsePK1(Parameters& rValues) override;
    void CalculateMaterialResponsePK2(Parameters& rValues) override;
    void CalculateMaterialResponseKirchhoff(Parameters& rValues) override;
    void CalculateMaterialResponseCauchy(Parameters& rValues) override;

    void FinalizeMaterialResponsePK1(Parameters& rValues) override;
    void FinalizeMaterialResponsePK2(Parameters& rValues) override;
    void FinalizeMaterialResponseKirchhoff(Parameters& rValues) override;
    void FinalizeMaterialResponseCauchy(Parameters& rValues) override;

    bool Has(const Variable<double>& rThisVariable) override;
    bool Has(const Variable<int>& rThisVariable) override;
    bool Has(const Variable<Vector>& rThisVariable) override;

    double& GetValue(const Variable<double>& rThisVariable, double& rValue) override;
    int& GetValue(const Variable<int>& rThisVariable, int& rValue) override;
    Vector& GetValue(const Variable<Vector>& rThisVariable, Vector& rValue) override;

    double& CalculateValue(
        Parameters& rParameters,
        const Variable<double>& rThisVariable,
        double& rValue) override;

    Vector& CalculateValue(
        Parameters& rParameters,
        const Variable<Vector>& rThisVariable,
        Vector& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override
    {
        return "PlaneStressJ2ElastoPlasticLaw";
    }

private:
    struct State
    {
        Tensor plastic_strain{};
        Tensor stress{};
        PublicVector in_plane_strain{};
        double alpha = 0.0;
        double epsilon_zz = 0.0;
        double plastic_dissipation = 0.0;
    };

    struct Material
    {
        double youngs_modulus = 0.0;
        double poisson_ratio = 0.0;
        double yield_stress = 0.0;
        double hardening_modulus = 0.0;
        double shear_modulus = 0.0;
        double lame_lambda = 0.0;
    };

    struct Update3D
    {
        State state;
        std::array<Tensor, 6> tangent_columns{};
        double equivalent_stress = 0.0;
        bool plastic = false;
    };

    struct LocalResult
    {
        State state;
        Tangent3 tangent{};
        double equivalent_stress = 0.0;
        double plane_stress_residual = 0.0;
        double yield_residual = 0.0;
        int plane_stress_iterations = 0;
        int local_substep_count = 1;
        int maximum_substep_depth = 0;
        bool tangent_fallback_used = false;
        bool bracket_fallback_used = false;
    };

    static Material ReadMaterial(const Properties& rProperties);
    static PublicVector ReadPublicStrain(Parameters& rValues);
    static Tensor PublicToTensor(const PublicVector& rStrain, double EpsilonZZ);
    static Tensor Add(const Tensor& rA, const Tensor& rB);
    static Tensor Subtract(const Tensor& rA, const Tensor& rB);
    static Tensor Scale(double Factor, const Tensor& rA);
    static double Trace(const Tensor& rA);
    static Tensor Deviator(const Tensor& rA);
    static double DoubleContract(const Tensor& rA, const Tensor& rB);
    static double VonMises(const Tensor& rStress);
    static Tensor ElasticAction(const Material& rMaterial, const Tensor& rStrain);
    static Update3D RadialReturn3D(
        const Tensor& rTargetStrain,
        const State& rPrevious,
        const Material& rMaterial);
    static Tangent3 CondensePlaneStressTangent(const Update3D& rUpdate);
    static LocalResult SolvePlaneStress(
        const PublicVector& rTarget,
        const State& rPrevious,
        const Material& rMaterial);
    static LocalResult NewtonPlaneStress(
        const PublicVector& rTarget,
        const State& rPrevious,
        const Material& rMaterial);
    static LocalResult BracketPlaneStress(
        const PublicVector& rTarget,
        const State& rPrevious,
        const Material& rMaterial);
    static double EpsilonZZPredictor(
        const PublicVector& rTarget,
        const State& rPrevious,
        const Material& rMaterial);
    static LocalResult MakeLocalResult(
        const Update3D& rUpdate,
        const PublicVector& rTarget,
        double EpsilonZZ,
        const Material& rMaterial,
        int Iterations,
        bool BracketFallbackUsed);
    static LocalResult IntegrateSegment(
        const PublicVector& rTarget,
        const State& rPrevious,
        const Material& rMaterial,
        int Depth);
    static Tangent3 CompleteMappingFiniteDifferenceTangent(
        const PublicVector& rTarget,
        const State& rPrevious,
        const Material& rMaterial);
    static LocalResult Integrate(
        const PublicVector& rTarget,
        const State& rPrevious,
        const Material& rMaterial);
    static bool SameTarget(const PublicVector& rA, const PublicVector& rB);

    void CalculateResponse(Parameters& rValues);
    void FinalizeResponse(Parameters& rValues);
    const LocalResult& CurrentResult() const;

    State mCommittedState;
    LocalResult mTrialResult;
    bool mTrialIsValid = false;
    int mTotalConstitutiveCalls = 0;
    int mTotalElasticCalls = 0;
    int mTotalPlasticCalls = 0;
    int mTotalLocallySubsteppedCalls = 0;
    int mTotalLocalSubsteps = 0;
    int mMaximumSubstepDepth = 0;
    int mMaximumPlaneStressIterations = 0;
    int mTotalTangentFallbackCalls = 0;
    int mTotalBracketFallbackCalls = 0;
    double mMaterialIntegrationWallTime = 0.0;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
