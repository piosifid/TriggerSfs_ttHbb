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
        self.events["JetGood"], self.jetGoodMask = custom_jet_selection(
            self.events, "Jet", self.params,
            self._year, leptons_collection="LeptonGood"
        )

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_before_presel(variation=variation)

        self.events["JetGood"] = ak.with_field(
            self.events["JetGood"], abs(self.events["JetGood"]["eta"]), "abseta"
        )

        bTaggers =  ["btagDeepFlavB", "btagPNetB", "btagRobustParTAK4B"]
        bTaggerCorrlibNames =  ["deepJet", "particleNet", "robustParticleTransformer"]
        cset = correctionlib.CorrectionSet.from_file(self.params["jet_scale_factors"]["btagSF"][self._year]["file"])
        for btagName, btagAlgo in zip(bTaggerCorrlibNames, bTaggers):
            for wp in ["L", "M", "T", "XT", "XXT"]:
                fieldName = "BJetGood_"+btagName+"_"+wp 
                wp_value = cset[btagName+"_wp_values"].evaluate(wp)
                self.events[fieldName] = btagging_custom(
                    self.events["JetGood"], btagAlgo, wp_value
                )
                # print('"bjets_{}_pt_eta_flav" : btag_sf_hist("{}"),'.format(fieldName[9:], fieldName))
