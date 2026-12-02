#if defined(KRATOS_PYTHON)

#include <pybind11/pybind11.h>

#include "custom_constitutive/plane_stress_j2_elastoplastic_law.h"
#include "custom_constitutive/plane_stress_j2_projected_law.h"
#include "custom_constitutive/plane_stress_j2_projected_5d_law.h"
#include "shell_constitutive_laws_application.h"
#include "shell_constitutive_laws_application_variables.h"
#include "includes/constitutive_law.h"
#include "includes/define_python.h"

namespace Kratos::Python
{
namespace py = pybind11;

PYBIND11_MODULE(KratosShellConstitutiveLawsApplication, m)
{
    py::class_<
        KratosShellConstitutiveLawsApplication,
        KratosShellConstitutiveLawsApplication::Pointer,
        KratosApplication>(m, "KratosShellConstitutiveLawsApplication")
        .def(py::init<>());

    py::class_<
        PlaneStressJ2ElastoPlasticLaw,
        PlaneStressJ2ElastoPlasticLaw::Pointer,
        ConstitutiveLaw>(m, "PlaneStressJ2ElastoPlasticLaw")
        .def(py::init<>());

    py::class_<
        PlaneStressJ2ProjectedLaw,
        PlaneStressJ2ProjectedLaw::Pointer,
        ConstitutiveLaw>(m, "PlaneStressJ2ProjectedLaw")
        .def(py::init<>());

    py::class_<NormalElasticNoTensionPlaneStressLaw,
        NormalElasticNoTensionPlaneStressLaw::Pointer, ConstitutiveLaw>(
        m, "NormalElasticNoTensionPlaneStressLaw").def(py::init<>());

    py::class_<PlaneStressJ2Projected5DLaw, PlaneStressJ2Projected5DLaw::Pointer, ConstitutiveLaw>(
        m, "PlaneStressJ2Projected5DLaw").def(py::init<>());

    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_ISOTROPIC_HARDENING_MODULUS)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_PLASTIC_STRAIN_VECTOR)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_PLASTIC_DISSIPATION)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_LOCAL_SUBSTEP_COUNT)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_LOCAL_SUBSTEP_DEPTH)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_LOCAL_RETURN_ITERATIONS)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_PLANE_STRESS_RESIDUAL)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_YIELD_RESIDUAL)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_TANGENT_FALLBACK_USED)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_PLANE_STRESS_BRACKET_FALLBACK_USED)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_TOTAL_CONSTITUTIVE_CALLS)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_TOTAL_ELASTIC_CALLS)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_TOTAL_PLASTIC_CALLS)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_TOTAL_LOCALLY_SUBSTEPPED_CALLS)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_TOTAL_LOCAL_SUBSTEPS)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_MAXIMUM_SUBSTEP_DEPTH)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_MAXIMUM_PLANE_STRESS_ITERATIONS)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_TOTAL_TANGENT_FALLBACK_CALLS)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_TOTAL_BRACKET_FALLBACK_CALLS)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SHELL_CL_MATERIAL_INTEGRATION_WALL_TIME)
}

} // namespace Kratos::Python

#endif
