#pragma once
#include "includes/kratos_application.h"
#include "custom_conditions/fixed_pair_shell_contact_condition.h"
namespace Kratos {
class KRATOS_API(SHELL_CONTACT_APPLICATION) KratosShellContactApplication : public KratosApplication {
public:
    KRATOS_CLASS_POINTER_DEFINITION(KratosShellContactApplication);
    KratosShellContactApplication();
    void Register() override;
private:
    const FixedPairShellContactCondition<3,3> mCondition3D3N;
    const FixedPairShellContactCondition<4,4> mCondition3D4N;
    const FixedPairShellContactCondition<3,4> mCondition3D3N4N;
    const FixedPairShellContactCondition<4,3> mCondition3D4N3N;
};
}
