from coffea.util import load
import hist
from hist import Hist
import numpy as np
import mplhep as hep
import matplotlib.pyplot as plt
import yaml 

# with open("./params/plotting_config_DL.yaml") as f:
    # plotConfDict = yaml.safe_load(f)
plotConfDict = {
    "ttB": [
        "TTTo2L2Nu__ttB",
        "TTToLNu2Q__ttB"
    ],
    "ttC": [
        "TTTo2L2Nu__ttC",
        "TTToLNu2Q__ttC"
    ],
    "ttLF": [
        "TTTo2L2Nu__ttLF",
        "TTToLNu2Q__ttLF"
    ],
    "VV": [
        "WWto2L2Nu",
        "WZto3LNu",
        "WtoLNu+jets"
    ],
    "ttV": [
        "TTZ-ZtoQQ",
        "TTNuNu",
        "TTLNu",
        "TTLL"
    ],
    "single t": [
        "TWto2L2Nu"
    ],    
    "DY": [
        "DYJetsToLL"
    ],
    "ttH(bb)": [
        "TTH_Hto2B"
    ]
}

# print(plotConfDict["plotting_style"]["samples_groups"])

inputFile = load("./output_all.coffea")

# dataSum, MCsum = 0, 0
# for key, dic in inputFile["variables"]["LeptonGood_pt_1"].items():
#     for k2, d2 in dic.items():
#         print(k2, key)
#         if k2.startswith("DATA"):
#             print(sum(d2[hist.loc("MimMll"), :].to_numpy()[0]))
#             dataSum += sum(d2[hist.loc("MimMll"), :].to_numpy()[0])
#         else:
#             print(sum(d2[hist.loc("MimMll"), hist.loc("nominal"), :].to_numpy()[0]))
#             MCsum += sum(d2[hist.loc("MimMll"), hist.loc("nominal"), :].to_numpy()[0])
#             print("MCsum: ", MCsum)
# print("dataSum: {}, MCSum: {}".format(dataSum, MCsum))

# print("| Cut | Number of events |\n| :--- | :--- |")

# for cutStep in inputFile["cutflow"].keys():
#     CutFlowDict = inputFile["cutflow"][cutStep]["DATA_EGamma_2022_postEE_EraE"]
#     # CutFlowDict = inputFile["cutflow"][cutStep]["TTTo2L2Nu_2022_postEE"]
#     # nEvents=11
#     if isinstance(CutFlowDict, dict):
#         for sample in CutFlowDict.keys():
#             nEvents = CutFlowDict[sample]
#     else:
#         nEvents = (CutFlowDict)
#     print("| {} | {} |".format(cutStep, nEvents))

cutflowVals = {}

for cat, sampDict in inputFile["sumw"].items():
    # print("\n"+"#"*50+"\n",cat)
    cutflowVals[cat] = {}
    for subkey, valDict in sampDict.items():
        for sampleName, cutFlowValue in valDict.items():
            cutflowVals[cat][sampleName] = cutFlowValue
# print(cutflowVals)

cut_columns_ee = [k for k in cutflowVals.keys() if k.endswith("EE")]
cut_columns_em = [k for k in cutflowVals.keys() if k.endswith("EM")]
cut_columns_mm = [k for k in cutflowVals.keys() if k.endswith("MM")]
cut_columns_others = [k for k in cutflowVals.keys() if k not in [*cut_columns_ee, *cut_columns_em, *cut_columns_mm]]

# print()
cut_coluns = cut_columns_others
sumVals = {}

        # print("    "+subkey+":\n        ", inputFile["sumw"][key][subkey])
Tab = "| Category | "
for cat in cut_coluns: 
    Tab += cat + " |"
    sumVals[cat] = 0
Tab += "\n| "
for cat in cut_coluns: 
    Tab += " :--- |"

for sampGroup, sampList in plotConfDict.items():
    Tab += "\n| {} |".format(sampGroup)
    for cat in cut_coluns:
        val = sum([cutflowVals[cat][samp] for samp in sampList])
        sumVals[cat] += val
        Tab += "{:.1f} |".format(val)
Tab += "\n| Sum MC |"
for cat in cut_coluns: Tab += " {:.1f} |".format(sumVals[cat])
# MCsamps = [k for k in ]
print(Tab)
print(list(cutflowVals["twoOSLeptons"].keys()))
# print("| Category | " + cut_coluns for k in )