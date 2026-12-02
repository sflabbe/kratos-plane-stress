#pragma once

#include <array>
#include <cstddef>

#include "custom_constitutive/linear_plane_stress.h"

namespace Kratos
{

/**
 * @brief Narrow perfect-plastic associated J2 law for small-strain plane stress.
 *
 * Public strain/stress ordering follows Kratos plane stress:
 *   strain = [eps_xx, eps_yy, gamma_xy]
 *   stress = [sigma_xx, sigma_yy, tau_xy]
 *
 * The plastic corrector is the classical projected plane-stress return.  In
 * modal coordinates m=(sx+sy)/2, d=(sx-sy)/2, t=tau_xy, the correction has
 * two stiffnesses a=E/[3(1-nu)] and b=2G and one scalar consistency root.
 * The scalar residual is strictly decreasing and convex for the physical
 * isotropic range.  Newton starts at the analytic lower bound and no nested
 * epsilon_zz solve, bracket search, bisection, substepping, hardening or
 * numerical tangent is used by this V1 law.
 */
class KRATOS_API(SHELL_CONSTITUTIVE_LAWS_APPLICATION) PlaneStressJ2ProjectedLaw
    : public LinearPlaneStress
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(PlaneStressJ2ProjectedLaw);

    using BaseType = LinearPlaneStress;
    using SizeType = std::size_t;
    using Array3 = std::array<double, 3>;
    using Matrix3 = std::array<Array3, 3>;

    using BaseType::CalculateValue;
    using BaseType::GetValue;
    using BaseType::Has;

    PlaneStressJ2ProjectedLaw();
    PlaneStressJ2ProjectedLaw(const PlaneStressJ2ProjectedLaw& rOther) = default;
    ~PlaneStressJ2ProjectedLaw() override = default;

    ConstitutiveLaw::Pointer Clone() const override;

    bool RequiresFinalizeMaterialResponse() override
    {
        return true;
    }

    void InitializeMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    // Fuse the combined stress/tangent request into one local return.
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;

    bool Has(const Variable<double>& rThisVariable) override;
    bool Has(const Variable<Vector>& rThisVariable) override;
    bool Has(const Variable<Matrix>& rThisVariable) override;

    double& GetValue(const Variable<double>& rThisVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rThisVariable, Vector& rValue) override;
    Matrix& GetValue(const Variable<Matrix>& rThisVariable, Matrix& rValue) override;

    double& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<double>& rThisVariable,
        double& rValue) override;

    Vector& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<Vector>& rThisVariable,
        Vector& rValue) override;

    Matrix& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<Matrix>& rThisVariable,
        Matrix& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override
    {
        return "PlaneStressJ2ProjectedLaw";
    }

protected:
    void CalculateElasticMatrix(
        ConstitutiveLaw::VoigtSizeMatrixType& rConstitutiveMatrix,
        ConstitutiveLaw::Parameters& rValues) override;

    void CalculatePK2Stress(
        const ConstitutiveLaw::StrainVectorType& rStrainVector,
        ConstitutiveLaw::StressVectorType& rStressVector,
        ConstitutiveLaw::Parameters& rValues) override;

private:
    struct IntegrationResult
    {
        Array3 stress{0.0, 0.0, 0.0};
        Matrix3 tangent{{{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}};
        std::array<double, 4> plastic_strain_tensor{0.0, 0.0, 0.0, 0.0};
        double alpha = 0.0;
        double plastic_dissipation = 0.0;
        double q_trial = 0.0;
        double q_final = 0.0;
        double kappa = 0.0;
        int iterations = 0;
        bool elastic = true;
    };

    Vector mCommittedStrain;
    Vector mCommittedStress;
    Vector mTrialStress;
    bool mTrialStressIsValid = false;
    Vector mCommittedPlasticStrainTensor; // [ep_xx, ep_yy, ep_zz, ep_xy] true tensor shear
    double mEquivalentPlasticStrain = 0.0;
    double mPlasticDissipation = 0.0;

    void ResetState();

    IntegrationResult Integrate(
        const ConstitutiveLaw::StrainVectorType& rTargetStrain,
        const Properties& rProperties) const;

    ConstitutiveLaw::StrainVectorType CurrentTargetStrain(ConstitutiveLaw::Parameters& rValues);

    static Matrix3 ElasticMatrix(double E, double Nu);
    static double PlaneStressVonMises(const Array3& rStress);
    static Array3 Modal(const Array3& rStress);
    static Array3 FromModal(const Array3& rModal);
    static bool IsFinite(const Array3& rValues);
    static bool IsFinite(const Matrix3& rValues);

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, LinearPlaneStress)
        rSerializer.save("CommittedStrain", mCommittedStrain);
        rSerializer.save("CommittedStress", mCommittedStress);
        rSerializer.save("CommittedPlasticStrainTensor", mCommittedPlasticStrainTensor);
        rSerializer.save("EquivalentPlasticStrain", mEquivalentPlasticStrain);
        rSerializer.save("PlasticDissipation", mPlasticDissipation);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, LinearPlaneStress)
        rSerializer.load("CommittedStrain", mCommittedStrain);
        rSerializer.load("CommittedStress", mCommittedStress);
        mTrialStress = mCommittedStress;
        mTrialStressIsValid = true;
        rSerializer.load("CommittedPlasticStrainTensor", mCommittedPlasticStrainTensor);
        rSerializer.load("EquivalentPlasticStrain", mEquivalentPlasticStrain);
        rSerializer.load("PlasticDissipation", mPlasticDissipation);
    }
};

} // namespace Kratos
