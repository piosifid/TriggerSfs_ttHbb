import awkward as ak
import numpy as np
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.jets import btagging
from custom_cut_functions import custom_jet_selection
import correctionlib

class jetSelectionV12(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        self.isRun3 = True if self.params["run_period"]=='Run3' else False

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)
        self.events["JetGood"], self.jetGoodMask = custom_jet_selection(
            self.events, "Jet", self.params,
            self._year, leptons_collection="LeptonGood"
        )

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_after_presel(variation=variation)

        self.events["JetGood"] = ak.with_field(
            self.events["JetGood"], abs(self.events["JetGood"]["eta"]), "abseta"
        )