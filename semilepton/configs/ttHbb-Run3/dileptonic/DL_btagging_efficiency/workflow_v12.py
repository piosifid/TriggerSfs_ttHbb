import awkward as ak
import numpy as np
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.deltaR_matching import metric_eta, metric_phi
from pocket_coffea.lib.deltaR_matching import object_matching
from pocket_coffea.lib.parton_provenance import get_partons_provenance_ttHbb, get_partons_provenance_ttbb4F, get_partons_provenance_tt5F
from pocket_coffea.lib.objects import get_dilepton
from pocket_coffea.lib.jets import btagging
from custom_cut_functions import btagging_custom
import correctionlib

class ttHbb_Run3Test(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        self.isRun3 = True if self.params["run_period"]=='Run3' else False

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)
        self.events["ll"] = get_dilepton(
            self.events.ElectronGood, self.events.MuonGood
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
