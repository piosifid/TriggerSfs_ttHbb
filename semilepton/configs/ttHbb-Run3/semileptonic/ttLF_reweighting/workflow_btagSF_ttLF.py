import awkward as ak
import numpy as np
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.jets import btagging
from custom_cut_functions import btagging_custom
import correctionlib

class btagSFfixedWP_ttLF(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        self.isRun3 = True if self.params["run_period"]=='Run3' else False

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)
        
        self.events["LightJetGood"] = btagging(
            self.events["JetGood"],
            self.params.btagging.working_point[self._year],
            wp=self.params.object_preselection.Jet["btag"]["wp"],
            veto=True
        )

    def define_common_variables_before_presel(self, variation):
        super().define_common_variables_before_presel(variation=variation)

        # Compute the scalar sum of the transverse momenta of the b-jets and light jets
        self.events["BJetGood_Ht"] = ak.sum(abs(self.events.BJetGood.pt), axis=1)
        self.events["LightJetGood_Ht"] = ak.sum(abs(self.events.LightJetGood.pt), axis=1)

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
