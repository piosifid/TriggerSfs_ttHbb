import sys
import awkward as ak
import numpy as np
import correctionlib

from .workflow import ttHbbFullyHadronicProcessor
from tthbb_fh.lib.cuts.custom_cut_functions import btagging_custom

class btagSFfixedWP(ttHbbFullyHadronicProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        self.isRun3 = True if self.params["run_period"]=='Run3' else False

    def apply_object_preselection(self, variation):
        return super().apply_object_preselection(variation)

        # jet id correction for nanoAOD v12 (it gets fixed for 2024 because of v15)
        if self._year in ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']:
            self.events["JetGood"], self.jetGoodMask = custom_jet_selection(
                self.events, "Jet", self.params,
                self._year, leptons_collection="LeptonGood"
            )


    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_after_presel(variation=variation)

        if self._year in ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']:
            bTaggers =  ["btagDeepFlavB", "btagPNetB", "btagRobustParTAK4B"]
            bTaggerCorrlibNames =  ["deepJet", "particleNet", "robustParticleTransformer"]
        elif self._year in ['2024']:
            bTaggers =  ["btagUParTAK4B"]
            bTaggerCorrlibNames =  ["UParTAK4"]
        cset = correctionlib.CorrectionSet.from_file(self.params["jet_scale_factors"]["btagSF"][self._year]["file"])
        for btagName, btagAlgo in zip(bTaggerCorrlibNames, bTaggers):
            for wp in ["L", "M", "T", "XT", "XXT"]:
                fieldName = "BJetGood_"+btagName+"_"+wp
                wp_value = cset[btagName+"_wp_values"].evaluate(wp)
                self.events[fieldName] = btagging_custom(
                    self.events["JetGood"], btagAlgo, wp_value
                )
                # print('"bjets_{}_pt_eta_flav" : btag_sf_hist("{}"),'.format(fieldName[9:], fieldName))
