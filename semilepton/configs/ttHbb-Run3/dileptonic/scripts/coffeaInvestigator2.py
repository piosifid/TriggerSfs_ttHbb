from coffea.util import load
import hist
import numpy as np
import mplhep as hep
import matplotlib.pyplot as plt
import yaml 

inputFile1 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_Data_MC/output_all.coffea")


nBins = len(inputFile1["sumw"].keys())
data_vals = np.zeros(nBins)
year = ""
hist_dict = {}

for proc in inputFile1["sumw"][list(inputFile1["sumw"].keys())[0]].items():
    proc = proc[0]
    year = "20"+proc.split("_20")[-1]
    if not proc.startswith("DATA_"):
        hist_dict[proc] = np.zeros(nBins)

for i, stage in enumerate(inputFile1["sumw"].keys()):
    for proc, vals in inputFile1["cutflow"][stage].items():
        if proc.startswith("DATA_"):
            if type(vals)==int:
                data_vals[i] += vals
            elif type(vals)==dict:
                data_vals[i] += vals[proc[:-(len(proc.split("_20")[-1])+3)]+"__rmOverlap"]
for i, proc_dict in enumerate(inputFile1["sumw"].values()):
    for proc, vals in proc_dict.items():
        # if proc.startswith("DATA_"): continue
        if type(vals)==int:
            hist_dict[proc][i] += vals
        elif type(vals)==dict:
            # print(proc)
            # print(vals.keys())
            # print(len(proc.split("_20")[-1]))
            # print(proc[:-(len(proc.split("_20")[-1])+3)])
            if len(vals.keys())==1:
                hist_dict[proc][i] += list(vals.values())[0]
            else:
                hist_dict[proc][i] += vals[proc[:-(len(proc.split("_20")[-1])+3)]]
        else:
            raise Exception("Wrong types")
# data_vals = hist_dict["DATA"]
# hist_dict.pop("DATA")
mc_sum = sum(list(hist_dict.values()))
mc_labels = [proc[:-(len(proc.split("_20")[-1])+3)] for proc in hist_dict.keys()]
stage_labels = list(inputFile1["sumw"].keys())

fig, ax = plt.subplots(2,1,height_ratios=[3,1], figsize=(7,7),sharex=True)
hep.cms.label("Private Work", data=True,year=year, ax=ax[0],com=13.6)
hep.histplot((data_vals, range(nBins+1)), label="Data", histtype="errorbar",color="black",ax=ax[0])
hep.histplot([(mc_vals, range(nBins+1)) for mc_vals in hist_dict.values()], stack=True, histtype="fill", ax=ax[0], label=mc_labels)
hep.histplot((data_vals/mc_sum, range(nBins+1)), yerr=np.sqrt(data_vals)/np.abs(mc_sum), histtype="errorbar", color="black", ax=ax[1])
ax[0].set_ylabel("Counts")
ax[0].legend(ncol=2)
ax[0].set_yscale("log")
ax[0].set_ylim((0.5, max(max(data_vals), max(mc_sum))*100))
ax[1].set_ylabel("Data/MC")
ax[1].axhline(y=1, xmin=0, xmax=nBins, color="red",linestyle="--")
ax[1].set_ylim((0.5, 1.5))
ax[1].set_xticks(np.array(range(nBins))+0.5, stage_labels, rotation="vertical")
ax[1].set_xlim(0, nBins)
# ax[1].set_xticklabels(stage_labels, )
plt.tight_layout(pad=0.1)
plt.savefig(f"plot_cutlfow_test.pdf")