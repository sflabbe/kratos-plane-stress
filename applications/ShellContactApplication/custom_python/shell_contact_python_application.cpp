#if defined(KRATOS_PYTHON)
#include <pybind11/pybind11.h>
#include "includes/model_part.h"
#include "includes/kratos_components.h"
#include "includes/define_python.h"
#include "shell_contact_application.h"
#include "shell_contact_application_variables.h"
namespace Kratos::Python {
namespace py=pybind11;
namespace {
template<std::size_t NS,std::size_t NM>
Condition::Pointer MakeCondition(IndexType Id, Element& s, Element& m, Properties::Pointer p)
{
    auto c=Kratos::make_intrusive<FixedPairShellContactCondition<NS,NM>>(Id,s.pGetGeometry(),p,m.pGetGeometry());
    c->SetFaceOffsets(0.5*s.GetProperties()[THICKNESS],0.5*m.GetProperties()[THICKNESS]);
    return c;
}
Condition::Pointer AddFixedPair(ModelPart& rPart,IndexType Id,IndexType SlaveId,IndexType MasterId,IndexType PropertyId)
{
    auto& root=rPart.GetRootModelPart();
    KRATOS_ERROR_IF(SlaveId==MasterId || root.HasCondition(Id)) << "Duplicate condition ID or self-pair.";
    auto& s=root.GetElement(SlaveId); auto& m=root.GetElement(MasterId);
    KRATOS_ERROR_IF_NOT(s.GetProperties().Has(THICKNESS) && m.GetProperties().Has(THICKNESS)) << "Missing shell THICKNESS.";
    auto p=root.pGetProperties(PropertyId);
    const auto ns=s.GetGeometry().PointsNumber(), nm=m.GetGeometry().PointsNumber();
    for (const auto& sn : s.GetGeometry()) {
        for (const auto& mn : m.GetGeometry()) {
            KRATOS_ERROR_IF(sn.Id()==mn.Id()) << "Contact pair must have distinct physical nodes.";
        }
    }
    KRATOS_ERROR_IF_NOT(s.GetGeometry().WorkingSpaceDimension()==3 && s.GetGeometry().LocalSpaceDimension()==2 && m.GetGeometry().WorkingSpaceDimension()==3 && m.GetGeometry().LocalSpaceDimension()==2) << "Only shell surface geometries supported.";
    Condition::Pointer c;
    if(ns==3 && nm==3) c=MakeCondition<3,3>(Id,s,m,p);
    else if(ns==4 && nm==4) c=MakeCondition<4,4>(Id,s,m,p);
    else if(ns==3 && nm==4) c=MakeCondition<3,4>(Id,s,m,p);
    else if(ns==4 && nm==3) c=MakeCondition<4,3>(Id,s,m,p);
    else KRATOS_ERROR << "Only TRI3 and QUAD4 pairings supported.";
    rPart.AddCondition(c);
    return c;
}
template<std::size_t NS,std::size_t NM>
void BindCondition(py::module& m,const char* name)
{
    using T=FixedPairShellContactCondition<NS,NM>;
    py::class_<T,typename T::Pointer,Condition>(m,name).def("ReferenceOverlapArea",&T::ReferenceOverlapArea);
}
}
PYBIND11_MODULE(KratosShellContactApplication,m) {
    py::class_<KratosShellContactApplication,KratosShellContactApplication::Pointer,KratosApplication>(m,"KratosShellContactApplication").def(py::init<>());
    BindCondition<3,3>(m,"FixedPairShellContactCondition3D3N");
    BindCondition<4,4>(m,"FixedPairShellContactCondition3D4N");
    BindCondition<3,4>(m,"FixedPairShellContactCondition3D3N4N");
    BindCondition<4,3>(m,"FixedPairShellContactCondition3D4N3N");
    m.def("AddFixedPairShellContactCondition",&AddFixedPair);
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m,SHELL_CONTACT_TANGENTIAL_PENALTY)
}
}
#endif
