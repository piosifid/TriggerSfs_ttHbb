from coffea.util import load
import hist
from hist import Hist
import numpy as np
import mplhep as hep
import matplotlib.pyplot as plt
import yaml 
CMAP_10 = [
    "#3f90da",
    "#ffa90e",
    "#bd1f01",
    "#94a4a2",
    "#832db6",
    "#a96b59",
    "#e76300",
    "#b9ac70",
    "#717581",
    "#92dadd",
]

COLOR_ALIASES = {
    "CMS_blue": CMAP_10[0],        # Blue
    "CMS_orange": CMAP_10[1],      # Orange
    "CMS_red": CMAP_10[2],         # Red
    "CMS_gray": CMAP_10[3],        # Gray
    "CMS_purple": CMAP_10[4],      # Purple
    "CMS_brown": CMAP_10[5],       # Brown
    "CMS_dark_orange": CMAP_10[6], # Dark Orange
    "CMS_beige": CMAP_10[7],       # Beige
    "CMS_dark_gray": CMAP_10[8],   # Dark Gray
    "CMS_light_blue": CMAP_10[9]   # Light Blue
}

proc_looks = {
    "TTH_Hto2B": {
        "label": "ttH(bb)",
        "color": COLOR_ALIASES["CMS_red"]
    },
    "TTTo2L2Nu__ttb": {
        "label": "tt+b",
        "color": COLOR_ALIASES["CMS_light_blue"]
    },
    "TTTo2L2Nu__ttbb": {
        "label": "tt+bb",
        "color": COLOR_ALIASES["CMS_purple"]
    },
    "TTTo2L2Nu__tt2b": {
        "label": "tt+2b",
        "color": COLOR_ALIASES["CMS_blue"]
    },
    "TTTo2L2Nu__ttC": {
        "label": "ttC",
        "color": COLOR_ALIASES["CMS_dark_orange"]
    },
    "TTTo2L2Nu__ttLF": {
        "label": "ttLF",
        "color": COLOR_ALIASES["CMS_orange"]
    },
    "TTToLNu2Q": {
        "label": "SL tt",
        "color": COLOR_ALIASES["CMS_dark_gray"]
    },
    "TTZ-ZtoQQ": {
        "label": "ttZ(qq)",
        "color": COLOR_ALIASES["CMS_gray"]
    },
    "TWto2L2Nu": {
        "label": "tW",
        "color": COLOR_ALIASES["CMS_brown"]
    },
}

hep.style.use("CMS")
# vars = ["mbb_dRmin"]


inputFile = load("/net/data_cms1b/user/nattland/ttHbb/outputs/output_eval_SvsB_balanced/output_all.coffea")
# inputFile = load("/net/data_cms1b/user/nattland/ttHbb/outputs/output_eval_SvsB/output_all.coffea")

# dataSum, MCsum = 0, 0
histoProcs = {}
for proc, dic in inputFile["variables"]["spascore_TTH_Hto2B_fineBins"].items():
# for proc, dic in inputFile["variables"]["spascore_TTH_Hto2B"].items():
    if proc.startswith("TTZ"): continue
    for samp, histo in dic.items():
        histo, binning = histo[hist.loc("baseline_all"), hist.loc("nominal"), :].to_numpy()
        if proc not in histoProcs.keys():
            histoProcs[proc] = histo
        else: 
            histoProcs[proc] += histo
bkgSum = sum([bkg_hist for bkg_key, bkg_hist in histoProcs.items() if not bkg_key.startswith("TTH")])
significance_vals = []
rebin_val = None
for bin_nr in range(len(binning)-1):
    sum_SR_bkg = sum(bkgSum[bin_nr:])
    if sum_SR_bkg == 0:
        rebin_val = bin_nr
        break
    sum_SR_sig = sum(histoProcs["TTH_Hto2B"][bin_nr:])
    significance_vals.append(sum_SR_sig/np.sqrt(sum_SR_bkg))


histStack, labelStack, colorStack = [], [], []
for proc, histo in histoProcs.items():
    rebinned_histo = histo[:rebin_val-1]
    rebinned_histo = np.append(rebinned_histo, sum(histo[rebin_val-1:]))
    histStack.append(rebinned_histo)
    colorStack.append(proc_looks[proc]["color"])
    labelStack.append(proc_looks[proc]["label"])
binning = binning[:rebin_val]
binning = np.append(binning, 1.)


fig, ax = plt.subplots(2,1,height_ratios=[5,2], figsize=(12,12),sharex=True)
hep.cms.label("Private Work", data=False, lumi=62.6, ax=ax[0],com=13.6)
hep.histplot(histStack, bins=binning, stack=True, histtype="fill", ax=ax[0], label=labelStack, color=colorStack)  
ax[0].set_xlabel(None)
ax[0].set_yscale("log")
ax[0].set_ylabel("Counts")
ax[0].legend(ncol=3, loc='upper right')  
hep.histplot((significance_vals, binning), histtype="step", ax=ax[1], color="red", label=r"$S, B=\int_{x}^{1}s, b\,\text{d}x\prime$")    
maxval = max(np.sum(histStack, axis=0))
maxSig = binning[np.argmax(significance_vals)]
print(np.max(significance_vals))
print(maxSig)
ax[0].set_ylim([0.6,maxval*1.5])
ax[1].legend()    
ax[1].set_xlim([0,1])
ax[1].axvline(maxSig)
ax[1].set_xlabel(r"Classifier Score $x$")
ax[1].set_ylabel(r"S/$\sqrt{B}$")
plt.tight_layout(pad=0.2)
plt.savefig("plot_SvsB_final_fineBins.pdf")

maxSigArg = np.argmax(significance_vals)
sizes = [sum(histi[maxSigArg:]) for histi in histStack]
# fig, ax = plt.subplots()
fig, ax = plt.subplots(figsize=(12,9.2))
pieLabels = ["{}, n={:.1f}".format(procLab, procSum) for procLab, procSum in zip(labelStack, sizes)]
# print(pieLabels)
ax.pie(sizes, explode=[0,0,0.1,0,0,0,0,0], labels=pieLabels, colors=colorStack, autopct='%1.1f%%',  pctdistance=0.87, labeldistance=1.1)

plt.tight_layout(pad=0.01)
plt.savefig("plot_SvsB_final_Pie.pdf")

