#pragma once

#include <array>

#include "custom_constitutive/linear_plane_stress.h"

namespace Kratos
{

class KRATOS_API(SHELL_CONSTITUTIVE_LAWS_APPLICATION) NormalElasticNoTensionPlaneStressLaw
    : public LinearPlaneStress
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(NormalElasticNoTensionPlaneStressLaw);

    using BaseType = LinearPlaneStress;
    using SizeType = std::size_t;

    NormalElasticNoTensionPlaneStressLaw() = default;
    NormalElasticNoTensionPlaneStressLaw(const NormalElasticNoTensionPlaneStressLaw& rOther) = default;
    ~NormalElasticNoTensionPlaneStressLaw() override = default;

    ConstitutiveLaw::Pointer Clone() const override;

    StressMeasure GetStressMeasure() override
    {
        return StressMeasure_PK2;
    }

    std::string Info() const override
    {
        return "NormalElasticNoTensionPlaneStressLaw";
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
    enum class Branch
    {
        Compression,
        Open,
        Slack,
    };

    struct Tensor2
    {
        double xx = 0.0;
        double yy = 0.0;
        double xy = 0.0;
    };

    struct SpectralState
    {
        double e1 = 0.0;
        double e2 = 0.0;
        Tensor2 p1;
        Tensor2 p2;
        double s1_trial = 0.0;
        double s2_trial = 0.0;
        Branch branch = Branch::Slack;
    };

    static SpectralState EvaluateSpectralState(
        const ConstitutiveLaw::StrainVectorType& rStrainVector,
        double YoungsModulus,
        double PoissonRatio);

    static Tensor2 Add(const Tensor2& rA, const Tensor2& rB);
    static Tensor2 Scale(double Factor, const Tensor2& rA);
    static double DoubleContract(const Tensor2& rA, const Tensor2& rB);

    static Tensor2 OpenTangentAction(
        const SpectralState& rState,
        const Tensor2& rPerturbation,
        double YoungsModulus);

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, LinearPlaneStress)
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, LinearPlaneStress)
    }
};

} // namespace Kratos
