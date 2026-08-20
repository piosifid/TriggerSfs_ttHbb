import awkward as ak
import numpy as np
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.jets import btagging
from custom_cut_functions import btagging_custom, custom_jet_selection
import correctionlib

class btagSFfixedWP(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        self.isRun3 = True if self.params["run_period"]=='Run3' else False

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)

        # jet id correction for nanoAOD v12 (it gets fixed for 2024 because of v15)
        if self._year in ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']:
            self.events["JetGood"], self.jetGoodMask = custom_jet_selection(
                self.events, "Jet", self.params,
                self._year, leptons_collection="LeptonGood"
            )

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_after_presel(variation=variation)

        self.events["JetGood"] = ak.with_field(
            self.events["JetGood"], abs(self.events["JetGood"]["eta"]), "abseta"
        )

        if self._year in ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']:
            bTaggers =  ["btagDeepFlavB", "btagPNetB", "btagRobustParTAK4B"]
            bTaggerCorrlibNames =  ["deepJet", "particleNet", "robustParticleTransformer"]
        elif self._year == "2024":
            bTaggers =  ["btagUParTAK4B"]
            bTaggerCorrlibNames =  ["UParTAK4"]

        cset = correctionlib.CorrectionSet.from_file(self.params["jet_scale_factors"]["btagSF"][self._year]["file"])
        for btagName, btagAlgo in zip(bTaggerCorrlibNames, bTaggers):
            for wp in ["L", "M", "T"]: #, "XT", "XXT"]:
                fieldName = "BJetGood_"+btagName+"_"+wp 
                wp_value = cset[btagName+"_wp_values"].evaluate(wp)
                self.events[fieldName] = btagging_custom(
                    self.events["JetGood"], btagAlgo, wp_value
                )