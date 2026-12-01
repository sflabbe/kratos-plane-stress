import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.ConstitutiveLawsApplication
from KratosShellConstitutiveLawsApplication import *  # noqa: F403
from KratosMultiphysics import _ImportApplication

application = KratosShellConstitutiveLawsApplication()  # noqa: F405
application_name = "KratosShellConstitutiveLawsApplication"

_ImportApplication(application, application_name)
