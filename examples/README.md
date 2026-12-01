# Structural mechanics validation examples

Each case is standalone, following the KratosMultiphysics/Examples validation layout (`README.md` and `source/`). Open a case directory and run `python MainKratos.py` from `source/`. All geometry, material, solver, boundary and output data live in standard Kratos inputs. No example imports repository helpers. See each case README for analytical targets and restrictions.

The three thin TRI3 cases intentionally retain the legacy `ShellThinElement3D3N` registered in the pinned v10.4.3 baseline. For modern MITC4, use the additional projected J2 case with stock thickness integration. Do not assign a 3-component law directly to MITC4. Do not use ideal NENT with MITC4 EAS without independent validation: an exactly slack or semidefinite tangent can make its internal condensation singular. No artificial stiffness has been introduced.

References: [official input tutorial](https://kratosmultiphysics.github.io/Kratos/pages/Kratos/For_Users/Tutorials/Kratos_Input_Files_And_Io.html), [official Examples repository](https://github.com/KratosMultiphysics/Examples), [pinned materials reader](https://github.com/KratosMultiphysics/Kratos/blob/v10.4.3/kratos/utilities/read_materials_utility.cpp).

## Optional shell face contact

The separate `contact_structural_mechanics/validation/` gallery follows the same canonical input convention. See [the contact application](../applications/ShellContactApplication/README.md). These examples need the opt-in native build and do not depend on custom constitutive laws.
