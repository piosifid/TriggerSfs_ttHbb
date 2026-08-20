import numpy as np
import awkward as ak
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from custom_cut_functions import btagging_custom
from pocket_coffea.lib.objects import btagging, jet_selection

class CTagStudiesProcessor(ttHbbBaseProcessor):

    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)

        self.events["CvBJetParT"] = btagging(self.events["JetGood"],
            self.params.ctagging_CvB_ParT.working_point[self._year],
            wp=self.params.object_preselection.Jet.btag.wp
        )
        self.events["CvLJetParT"] = btagging(self.events["JetGood"],
            self.params.ctagging_CvL_ParT.working_point[self._year],
            wp=self.params.object_preselection.Jet.btag.wp
        )
        self.events["BJetParT"] = btagging(self.events["JetGood"],
            self.params.btagging_ParT.working_point[self._year],
            wp=self.params.object_preselection.Jet.btag.wp
        )

    def count_objects(self, variation):
        super().count_objects(variation=variation)
        self.events["nCvBJetParT"] = ak.num(self.events.CvBJetParT)
        self.events["nCvLJetParT"] = ak.num(self.events.CvLJetParT)
        self.events["nBJetParT"]   = ak.num(self.events.BJetParT)

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_before_presel(variation=variation)

        self.events["JetGood"] = ak.with_field(
            self.events["JetGood"], abs(self.events["JetGood"]["eta"]), "abseta"
        )

        btag_name = ["B","CvB","CvL"]
        btag_algo = ["btagging_ParT", "ctagging_CvB_ParT", "ctagging_CvL_ParT"]
        
        for name, algo in zip (btag_name, btag_algo):
            for wp in ["L", "M", "T"]:
                field_name = "BJetGood_ParT_" + name + "_" + wp
                wp_value = self.params[f"{algo}"]["working_point"][self._year]["btagging_WP"][wp]
                algo_name = "btagRobustParTAK4" + name
                self.events[field_name] = btagging_custom(
                    self.events["JetGood"], algo_name, wp_value
                )
