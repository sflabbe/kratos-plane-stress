#include "shell_contact_application.h"
namespace Kratos {
namespace {
auto Triangle() { return Kratos::make_shared<Triangle3D3<Node>>(Geometry<Node>::PointsArrayType(3)); }
auto Quad() { return Kratos::make_shared<Quadrilateral3D4<Node>>(Geometry<Node>::PointsArrayType(4)); }
}
KratosShellContactApplication::KratosShellContactApplication()
    : KratosApplication("ShellContactApplication"),
      mCondition3D3N(0,Triangle(),nullptr,Triangle()),
      mCondition3D4N(0,Quad(),nullptr,Quad()),
      mCondition3D3N4N(0,Triangle(),nullptr,Quad()),
      mCondition3D4N3N(0,Quad(),nullptr,Triangle()) {}
void KratosShellContactApplication::Register() {
    KratosApplication::Register();
    KRATOS_REGISTER_VARIABLE(SHELL_CONTACT_TANGENTIAL_PENALTY)
    KRATOS_REGISTER_CONDITION("FixedPairShellContactCondition3D3N",mCondition3D3N)
    KRATOS_REGISTER_CONDITION("FixedPairShellContactCondition3D4N",mCondition3D4N)
    KRATOS_REGISTER_CONDITION("FixedPairShellContactCondition3D3N4N",mCondition3D3N4N)
    KRATOS_REGISTER_CONDITION("FixedPairShellContactCondition3D4N3N",mCondition3D4N3N)
}
}
