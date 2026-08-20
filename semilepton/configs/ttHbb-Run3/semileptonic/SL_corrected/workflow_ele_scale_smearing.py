import numpy as np
import awkward as ak
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor

class electronScaleSmearing(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        
    @classmethod
    def available_variations(cls):
            # Call the parent class method using super()
            vars = super().available_variations()
            # Add child-specific variations
            vars += ["ele_smearing", "ele_scale"]
            return vars