from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
import awkward as ak

class TriggerProcessor(ttHbbBaseProcessor):

    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation)
        
        higgs = self.events.LHEPart[(self.events.LHEPart.status==1)&(self.events.LHEPart.pdgId==25)]
        self.events["higgs"] = higgs

    
