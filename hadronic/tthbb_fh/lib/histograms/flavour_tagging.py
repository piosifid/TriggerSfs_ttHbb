from copy import deepcopy
import math
from typing import List
from pocket_coffea.lib.hist_manager import Axis, HistConf

default_axis_settings = {
    'jet_btagPNetQvG': {
        "field": "btagPNetQvG",
        "bins": 50,
        "start": 0.0,
        'stop': 1.0,
        "lim": (0, 1),
        'label': "AK4 PNet QvsG score",
    },
    'jet_btagRobustParTAK4QG': {
        "field": "btagRobustParTAK4QG",
        "bins": 50,
        "start": 0.0,
        'stop': 1.0,
        "lim": (0, 1),
        'label': "AK4 RobustParT QvsG score",
    },
    'jet_btagUParTAK4QvG': {
        "field": "btagUParTAK4QvG",
        "bins": 50,
        "start": 0.0,
        'stop': 1.0,
        "lim": (0, 1),
        'label': "AK4 UParT QvsG score",
    },
}

taggers_fields = {
    "v12": {
        "jet": [
            "btagPNetQvG", "btagRobustParTAK4QG"
        ]
    },
    "v15": {
        "jet": [
            "btagPNetQvG", "btagUParTAK4QvG"
        ]
    }
}

def jet_qg_hists(coll="JetGood", pos=None, fields=None, name=None, axis_settings=None, nano_version="v15", **kwargs):
    if name == None:
        name = coll
    out = {}
    for field in taggers_fields[nano_version]["jet"]:
        if fields == None or field in fields:
            hist_name = f"{name}_{field}"
            setting = deepcopy(default_axis_settings[f"jet_{field}"])
            if axis_settings != None and f"jet_{field}" in axis_settings:
                setting.update(axis_settings[f"jet_{field}"])
            setting["coll"] = coll
            # If the position argument is given the histogram is
            # created for the specific position
            if pos != None:
                setting["pos"] = pos
                # Avoid 0-indexing for the name of the histogram
                hist_name += f"_{pos+1}"
                setting["label"] = setting["label"] + " for Obj. #%i"%(pos+1)
                
            out[hist_name] = HistConf(
                axes=[
                    Axis(**setting),
                ],
                **kwargs
            )
    return out
    
def btag_sf_hist(colName):
    btagHistConf = HistConf(
        axes=[
            Axis(
                coll=colName,
                field="pt",
                bins=[20, 30, 50, 70, 100, 140, 200, 300, 600, 1000],
                label=colName+" pT",
                name="pt",
                pos=None),
            Axis(
                coll=colName,
                field="abseta",
                bins=[0, 1.305, 2.5],
                label=colName+" eta",
                name="abseta",
                pos=None),
            Axis(
                coll=colName,
                field="hadronFlavour",
                bins=[-0.5, 3.5, 4.5, 5.5],
                label=colName+" flav",
                name="flav",
                pos=None),
            Axis(
                coll=colName,
                field="nBJetTrue",
                bins=[0, 1, 2, 3, 4, 5, 6, 20], 
                label="nBJetTrue",
                name="nbjet",
                pos=None)

        ],
        no_weights=True
    )
    return btagHistConf