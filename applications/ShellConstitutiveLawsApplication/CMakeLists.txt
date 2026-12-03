set(CMAKE_INCLUDE_CURRENT_DIR ON)

message("**** configuring KratosShellConstitutiveLawsApplication ****")

include(pybind11Tools)

include_directories(${KRATOS_SOURCE_DIR}/kratos)
include_directories(${KRATOS_SOURCE_DIR}/applications/StructuralMechanicsApplication)
include_directories(${KRATOS_SOURCE_DIR}/applications/ConstitutiveLawsApplication)
include_directories(${CMAKE_CURRENT_SOURCE_DIR})

set(KRATOS_SHELL_CONSTITUTIVE_LAWS_APPLICATION_CORE_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/shell_constitutive_laws_application.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/shell_constitutive_laws_application_variables.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_constitutive/plane_stress_j2_elastoplastic_law.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_constitutive/plane_stress_j2_projected_law.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_constitutive/plane_stress_j2_projected_5d_law.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_constitutive/thickness_integrated_plane_stress_j2_projected_5d_section_law.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_constitutive/normal_elastic_no_tension_plane_stress_law.cpp
)

set(KRATOS_SHELL_CONSTITUTIVE_LAWS_APPLICATION_PYTHON_INTERFACE_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_python/shell_constitutive_laws_python_application.cpp
)

add_library(KratosShellConstitutiveLawsCore SHARED ${KRATOS_SHELL_CONSTITUTIVE_LAWS_APPLICATION_CORE_SOURCES})
target_link_libraries(
    KratosShellConstitutiveLawsCore
    PUBLIC
        KratosCore
        KratosStructuralMechanicsCore
        KratosConstitutiveLawsCore
)
set_target_properties(
    KratosShellConstitutiveLawsCore
    PROPERTIES COMPILE_DEFINITIONS "SHELL_CONSTITUTIVE_LAWS_APPLICATION=EXPORT,API"
)

pybind11_add_module(
    KratosShellConstitutiveLawsApplication
    MODULE THIN_LTO
    ${KRATOS_SHELL_CONSTITUTIVE_LAWS_APPLICATION_PYTHON_INTERFACE_SOURCES}
)
target_link_libraries(KratosShellConstitutiveLawsApplication PRIVATE KratosShellConstitutiveLawsCore)
set_target_properties(KratosShellConstitutiveLawsApplication PROPERTIES PREFIX "")

if(${CMAKE_SYSTEM_NAME} MATCHES "Windows")
    set_target_properties(KratosShellConstitutiveLawsApplication PROPERTIES SUFFIX .pyd)
endif()
if(${CMAKE_SYSTEM_NAME} MATCHES "Darwin")
    set_target_properties(KratosShellConstitutiveLawsApplication PROPERTIES SUFFIX .so)
endif()

kratos_python_install(
    ${INSTALL_PYTHON_USING_LINKS}
    ${CMAKE_CURRENT_SOURCE_DIR}/ShellConstitutiveLawsApplication.py
    KratosMultiphysics/ShellConstitutiveLawsApplication/__init__.py
)

install(TARGETS KratosShellConstitutiveLawsCore DESTINATION libs)
install(TARGETS KratosShellConstitutiveLawsApplication DESTINATION libs)

set(KRATOS_KERNEL "${KRATOS_KERNEL};KratosShellConstitutiveLawsCore" PARENT_SCOPE)
set(KRATOS_PYTHON_INTERFACE "${KRATOS_PYTHON_INTERFACE};KratosShellConstitutiveLawsApplication" PARENT_SCOPE)
