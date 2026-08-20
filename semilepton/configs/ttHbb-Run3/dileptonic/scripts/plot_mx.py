from coffea.util import load
import hist
import numpy as np
import mplhep as hep
import matplotlib.pyplot as plt
import yaml 
import awkward as ak
import vector

vector.register_awkward()

file = load("../v15_spanet/output_ttH_mX/output_all.coffea")
# masses = ["25"]
masses = ["450"]
mH_dict = {}
# print(file["columns"]["MC_ttHToBB_M-125"]["MC_ttHToBB_M-125_2024"]["baseline_all"].keys())
for mass in masses:
    mH_dict[mass] = []
    for i, reco_postfix in enumerate(["", "_reg", "_reg_nu"]):
        cols = file["columns"][f"MC_ttHToBB_M-{mass}"][f"MC_ttHToBB_M-{mass}_2024"]["baseline_all"]
        nJ = cols["JetGood_N"].value
        jets = ak.zip(
            {
                "pt": ak.unflatten(cols["JetGood_pt"+reco_postfix].value, nJ),
                "eta": ak.unflatten(cols["JetGood_eta"].value, nJ),
                "phi": ak.unflatten(cols["JetGood_phi"].value, nJ),
                "mass": ak.unflatten(cols["JetGood_mass"+reco_postfix].value, nJ)
            },
            with_name = "Momentum4D"
        )
        b1H_idx = cols["SPANetIdc_Idx_X_b1"].value
        b2H_idx = cols["SPANetIdc_Idx_X_b2"].value
        mask_h_reco = (b1H_idx>-1) & (b2H_idx>-1)
        b1H_idx, b2H_idx = b1H_idx[mask_h_reco], b2H_idx[mask_h_reco]
        jets_reco = jets[mask_h_reco]
        b1Hreco = jets_reco[np.arange(len(jets_reco)), b1H_idx]
        b2Hreco = jets_reco[np.arange(len(jets_reco)), b2H_idx]
        mHreco = (b1Hreco+b2Hreco).mass
        mH_dict[mass].append(mHreco)
        # print(mHreco)

mass = masses[0]
labels = []
for name, arr in zip(["normal", r"$p_T$-regressed", r"$p_T$-regressed with $\nu$"], mH_dict[mass]):
    arr = np.asarray(arr)
    mean = np.mean(arr)
    std = np.std(arr)
    labels.append(f"{name}\n μ={mean:.1f} GeV\n σ={std:.1f} GeV")

min_edge = -1
# max_edge = max(ak.flatten(mH_dict[mass]))
# print(max_edge)
max_edge = 800
binwidth = 10
bins = np.arange(min_edge,max_edge,binwidth)  # edges

# Plot
plt.style.use(hep.style.CMS)       # use mplhep CMS style
fig, ax = plt.subplots(figsize=(10, 7))

# overlayed step histograms (same bins). Let matplotlib choose colors.
ax.hist(mH_dict[mass],
        bins=bins,
        histtype="step",  # outlines only (no filling) - good for overlays
        linewidth=1.2,
        label=labels,
        alpha=1.0)        # full alpha for clarity with step type

# CMS labeling using mplhep helper
hep.cms.label(ax=ax, data=False, lumi='108.96 fb$^{-1}$')  # adjust lumi text as needed

ax.set_xlabel("Invariant mass [GeV]")
ax.set_ylabel("Events")
ax.legend(loc="best")
ax.set_xlim(min_edge, max_edge)

plt.tight_layout(pad=0.1)
# plt.show()
plt.savefig(f"mx_{mass}.png")