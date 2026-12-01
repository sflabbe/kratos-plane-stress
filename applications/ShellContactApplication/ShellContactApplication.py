import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.ContactStructuralMechanicsApplication
from KratosShellContactApplication import *  # noqa: F403
from KratosMultiphysics import _ImportApplication

application = KratosShellContactApplication()  # noqa: F405
application_name = "KratosShellContactApplication"
_ImportApplication(application, application_name)
