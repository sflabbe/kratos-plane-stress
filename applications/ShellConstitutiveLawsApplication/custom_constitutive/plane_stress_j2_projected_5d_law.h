#pragma once

#include <array>

#include "includes/constitutive_law.h"

namespace Kratos
{

/// Infinitesimal plane stress with transverse shear and perfect J2 plasticity.
/// The five work-conjugate entries are xx, yy, xy, yz, xz, with engineering
/// shear strains. The spatial dimension is three and only sigma_zz vanishes.
class KRATOS_API(SHELL_CONSTITUTIVE_LAWS_APPLICATION) PlaneStressJ2Projected5DLaw
    : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(PlaneStressJ2Projected5DLaw);

    using ConstitutiveLaw::CalculateValue;
    using ConstitutiveLaw::GetValue;
    using ConstitutiveLaw::Has;

    ConstitutiveLaw::Pointer Clone() const override;
    SizeType GetStrainSize() const override { return 5; }
    SizeType WorkingSpaceDimension() override { return 3; }
    StrainMeasure GetStrainMeasure() override { return StrainMeasure_Infinitesimal; }
    StressMeasure GetStressMeasure() override { return StressMeasure_Cauchy; }
    void GetLawFeatures(Features& rFeatures) override;
    std::string Info() const override { return "PlaneStressJ2Projected5DLaw"; }

    bool RequiresInitializeMaterialResponse() override { return false; }
    bool RequiresFinalizeMaterialResponse() override { return true; }
    void InitializeMaterial(const Properties&, const GeometryType&, const Vector&) override;
    int Check(const Properties&, const GeometryType&, const ProcessInfo&) const override;

    void CalculateMaterialResponseCauchy(Parameters& rValues) override;
    void CalculateMaterialResponsePK1(Parameters& rValues) override;
    void CalculateMaterialResponsePK2(Parameters& rValues) override;
    void CalculateMaterialResponseKirchhoff(Parameters& rValues) override;
    void FinalizeMaterialResponseCauchy(Parameters& rValues) override;
    void FinalizeMaterialResponsePK1(Parameters& rValues) override;
    void FinalizeMaterialResponsePK2(Parameters& rValues) override;
    void FinalizeMaterialResponseKirchhoff(Parameters& rValues) override;

    bool Has(const Variable<double>& rVariable) override;
    bool Has(const Variable<int>& rVariable) override;
    bool Has(const Variable<Vector>& rVariable) override;
    bool Has(const Variable<Matrix>& rVariable) override;
    double& GetValue(const Variable<double>&, double&) override;
    int& GetValue(const Variable<int>&, int&) override;
    Vector& GetValue(const Variable<Vector>&, Vector&) override;
    Matrix& GetValue(const Variable<Matrix>&, Matrix&) override;
    double& CalculateValue(Parameters&, const Variable<double>&, double&) override;
    int& CalculateValue(Parameters&, const Variable<int>&, int&) override;
    Vector& CalculateValue(Parameters&, const Variable<Vector>&, Vector&) override;
    Matrix& CalculateValue(Parameters&, const Variable<Matrix>&, Matrix&) override;

private:
    using Retained = std::array<double, 5>;
    using Tensor = std::array<double, 6>;
    using Tangent = std::array<Retained, 5>;

    struct Material;

    struct State
    {
        Retained strain{};  // xx, yy, xy, yz, xz, engineering strains
        Retained stress{};
        Tensor plastic{};   // xx, yy, zz, xy, yz, xz, true tensor entries
        double alpha = 0.0;
        double dissipation = 0.0;
        double equivalent_stress = 0.0;
        int corrections = 0;
    };

    State mCommitted;

    void CheckInitialState() const;
    State Integrate(Parameters&, const Material&, Tangent* pTangent = nullptr) const;
    static double& ScalarValue(const Variable<double>&, double&, const State&);
    static Vector& VectorValue(const Variable<Vector>&, Vector&, const State&);
    static Matrix& TensorValue(Matrix&, const State&);

    friend class Serializer;
    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
