#pragma once

#include "custom_constitutive/plane_stress_j2_elastoplastic_law.h"
#include "custom_constitutive/plane_stress_j2_projected_law.h"
#include "shell_constitutive_laws_application_variables.h"
#include "includes/kratos_application.h"
#include "custom_constitutive/normal_elastic_no_tension_plane_stress_law.h"

namespace Kratos
{

class KRATOS_API(SHELL_CONSTITUTIVE_LAWS_APPLICATION) KratosShellConstitutiveLawsApplication
    : public KratosApplication
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(KratosShellConstitutiveLawsApplication);

    KratosShellConstitutiveLawsApplication();
    ~KratosShellConstitutiveLawsApplication() override = default;

    void Register() override;

    std::string Info() const override
    {
        return "KratosShellConstitutiveLawsApplication";
    }

private:
    const NormalElasticNoTensionPlaneStressLaw mNormalElasticNoTensionPlaneStressLaw;
    const PlaneStressJ2ElastoPlasticLaw mPlaneStressJ2ElastoPlasticLaw;
    const PlaneStressJ2ProjectedLaw mPlaneStressJ2ProjectedLaw;
};

} // namespace Kratos
