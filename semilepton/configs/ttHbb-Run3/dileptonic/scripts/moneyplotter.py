from coffea.util import load
import hist
from hist import Hist
import numpy as np
import mplhep as hep
import matplotlib.pyplot as plt
import yaml 


hep.style.use("CMS")
# vars = ["mbb_dRmin"]
vars = ["mbb_dRmin", "mHiggsNone"]

inputFile = load("../DL_baseline/output_money_t/output_all.coffea")

# fakeData = []
# simProcs = []
for cat in ["baseline_all", "3j3b_all", "3j3b_cat", "4j3b_cat", "4j4b_cat"]:
    for var in vars:

        fakeData = []
        simProcs = []
        procLabels = []
        for procKey, proc in inputFile["variables"][var].items():
            if procKey.startswith("TTTo2"):
                # print(proc.keys())
                # procyear = procKey
                procLabels.append(procKey.split("__")[-1])
                simProcs.append(proc[list(proc.keys())[0]][cat, "nominal", :])
                fakeData.append(proc[list(proc.keys())[0]][cat, "nominal", :])
            elif procKey.startswith("TTH"):
                # print(procKey)
                simProcs.append(proc["TTH_Hto2B_2022_postEE"][cat, "nominal", :])
                procLabels.append("ttHbb")
            # print(procLabels)
        fakeDataBins = fakeData[0].to_numpy()[1]
        # print(fakeDataBins)
        # print(simProcs)
        fakeDataVals = sum(i.to_numpy()[0] for i in fakeData)
        simProcSum = sum(i.to_numpy()[0] for i in simProcs)
        fig, ax = plt.subplots(2,1,height_ratios=[3,1], figsize=(10,10),sharex=True)
        hep.cms.label("Private Work", data=True, lumi=26.67,year=2022, ax=ax[0],com=13.6)
        hep.histplot((fakeDataVals,fakeDataBins), label="Data", histtype="errorbar",color="black",ax=ax[0],yerr=np.sqrt(fakeDataVals))
        hep.histplot(simProcs[::], stack=True, histtype="fill", ax=ax[0], label=procLabels)
        hep.histplot((simProcSum/fakeDataVals, fakeDataBins), yerr=np.sqrt(simProcSum/5)/np.abs(fakeDataVals), histtype="errorbar", color="black", ax=ax[1])
        ax[0].set_ylabel("Counts")
        ax[0].legend()
        ax[1].set_ylabel("Data/MC")
        ax[1].axhline(y=1, xmin=0, xmax=12, color="red",linestyle="--")
        # plt.legend()
        plt.tight_layout(pad=0.1)
        plt.savefig(f"plot_money_statx5_{cat}_{var}.pdf")
        plt.close("all")

