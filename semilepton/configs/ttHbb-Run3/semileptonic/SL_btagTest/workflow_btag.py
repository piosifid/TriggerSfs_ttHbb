import numpy as np
import awkward as ak
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.objects import btagging, jet_selection

class BTagStudiesProcessor(ttHbbBaseProcessor):

    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)

        self.events["BJetDeepFlav"] = btagging(self.events["JetGood"],
            self.params.btagging_DeepFlav.working_point[self._year],
            wp=self.params.object_preselection.Jet.btag.wp
        )
        self.events["BJetPNet"] = btagging(self.events["JetGood"],
            self.params.btagging_PNet.working_point[self._year],
            wp=self.params.object_preselection.Jet.btag.wp
        )
        self.events["BJetParT"] = btagging(self.events["JetGood"],
            self.params.btagging_ParT.working_point[self._year],
            wp=self.params.object_preselection.Jet.btag.wp
        )

    def count_objects(self, variation):
        super().count_objects(variation=variation)
        self.events["nBJetDeepFlav"] = ak.num(self.events.BJetDeepFlav)
        self.events["nBJetPNet"]     = ak.num(self.events.BJetPNet)
        self.events["nBJetParT"]     = ak.num(self.events.BJetParT)

    def process_extra_after_presel(self, variation):
        # Integer index to label the different regions, based on the number of jets and the number of bjets score
        # 4j: 2b, 3b
        # 5j: 2b, 3b
        # >= 6j: 2b, 3b

        njet_list = [3,4,5]
        nbjet_list = [0,1,2,3]
        
        taggers = ["DeepFlav", "PNet", "ParT"]
        btag_index = {"DeepFlav": 0, "PNet":0, "ParT":0}
        for tagger in taggers:
            for j, nj in enumerate(njet_list):
                if (nj == njet_list[-1]):
                    mask_njet = (self.events.nJetGood >= nj)
                else: 
                    mask_njet = (self.events.nJetGood == nj)

                for b, bj in enumerate(nbjet_list):
                    if (bj == nbjet_list[-1]):
                        mask_nbjet = (self.events[f"nBJet{tagger}"] >= bj)
                    else:
                        mask_nbjet = (self.events[f"nBJet{tagger}"] == bj)

                    mask = mask_njet & mask_nbjet
                    btag_index[tagger] = ak.where(mask, len(nbjet_list)*j + b + 1 , btag_index[tagger])
                    #btag_index[tagger].append(a)
                    #btag_index = ak.where(mask, len(njet_list)*len(nbjet_list)*i + len(nbjet_list)*j + b + 1 , btag_index)
        
            self.events[f"index_{tagger}"] = btag_index[tagger]