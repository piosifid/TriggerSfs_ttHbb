import numpy as np
import awkward as ak
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor

class electronScaleSmearing(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
    
    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)
        self.events["JetGood"], self.jetGoodMask = custom_jet_selection(
            self.events, "Jet", self.params,
            self._year, leptons_collection="LeptonGood"
        )

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_before_presel(variation=variation)

        self.events["JetGood"] = ak.with_field(
            self.events["JetGood"], abs(self.events["JetGood"]["eta"]), "abseta"
        )

    @classmethod
    def available_variations(cls):
            # Call the parent class method using super()
            vars = super().available_variations()
            # Add child-specific variations
            vars += ["ele_smearing", "ele_scale"]
            return vars