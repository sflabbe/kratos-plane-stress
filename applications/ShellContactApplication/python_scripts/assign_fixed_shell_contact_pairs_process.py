"""Create explicitly listed shell pairs before solver initialization; no search."""
import KratosMultiphysics as KM
import KratosMultiphysics.ShellContactApplication as SCA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise TypeError("Expected Kratos Parameters")
    return AssignFixedShellContactPairsProcess(model, settings["Parameters"])


class AssignFixedShellContactPairsProcess(KM.Process):
    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(KM.Parameters(r'''{
            "model_part_name": "Structure",
            "first_condition_id": 1,
            "properties_id": 2,
            "pairs": []
        }'''))
        self.part = model[settings["model_part_name"].GetString()]
        self.settings = settings

    def ExecuteInitialize(self):
        if self.part.ProcessInfo[KM.IS_RESTARTED]:
            raise RuntimeError("Fixed-pair contact V1 does not support restart")
        pairs = self.settings["pairs"]
        seen = set()
        for i in range(pairs.size()):
            pair = pairs[i]
            if pair.size() != 2:
                raise ValueError("Each pair must contain [slave_element_id, master_element_id]")
            slave, master = pair[0].GetInt(), pair[1].GetInt()
            key = tuple(sorted((slave, master)))
            if key in seen or slave == master:
                raise ValueError("Duplicate or self contact pair")
            seen.add(key)
            SCA.AddFixedPairShellContactCondition(
                self.part, self.settings["first_condition_id"].GetInt()+i,
                slave, master, self.settings["properties_id"].GetInt())
