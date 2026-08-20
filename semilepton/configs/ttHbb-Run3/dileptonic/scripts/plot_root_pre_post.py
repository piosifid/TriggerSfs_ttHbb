import uproot
import numpy as np
import matplotlib.pyplot as plt
import mplhep as hep
import hist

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

# filePath = "/home/home4/institut_1b/nattland/ttHbb_analysis/CMSSW_14_1_0_pre4/src/SR_ttB_scaled_minCount20_init50/"
# filePath = "/home/home4/institut_1b/nattland/ttHbb_analysis/CMSSW_14_1_0_pre4/src/SR_ttbb_scaled_minCount20_init50/"
folderPath = "/home/home4/institut_1b/nattland/ttHbb_analysis/CMSSW_14_1_0_pre4/src/"
fileName = "fitDiagnostics.minC10_init50.root"

folderList = [
    "minCount10_init50_22_23"
]
# folderList = [
    # "minCount100_init500",
    # "rebin_0p2",
    # "rebin_quantile",
    # "spascore_quantile",
    # "SR_ttB_scaled_minCount20_init50",
    # "SR_ttbb_scaled_minCount20_init50",
    # "SR_ttbb_ttb_scaled_minCount20_init50",
    # "minCount10_init50"
# ]
# logscale = True
logscale = False

for folder in folderList:
    print(folder)
    filePath = folderPath+folder+"/"
    root_file = uproot.open(filePath+fileName)
    # print(root_file.keys())

    processes = [proc for proc in root_file["shapes_prefit"][list(root_file["shapes_prefit"].keys())[0]] if "data" not in proc and "total" not in proc]
    categories = [cat for cat in root_file["shapes_prefit"].keys() if "/" not in cat]
    # print(processes)
    # print(cats)

    pre_post_zip = zip(
        # ["prefit", "postfit"],
        ["postfit"],
        [root_file["shapes_fit_s"]]
        # [root_file["shapes_prefit"], root_file["shapes_fit_s"]]
    )
    for pre_post_str, category_dir in pre_post_zip:
        for category in categories:
            sim_histos, sim_labels, sim_colors = [], [], []
            tot_histo = category_dir[category]["total;1"].to_hist()
            xRange = -1
            nProc = [np.sum(category_dir[category][proci].to_numpy()[0]) for proci in processes]
            procSort = np.argsort(nProc)
            # print(nProc)
            # print(np.argsort(nProc))
            # print(processes)
            # print(np.array(processes)[procSort])
            for proc in np.array(processes)[procSort]:
                # print(proc)
                histo = category_dir[category][proc].to_hist()
                # histo.axes = hist.axis.Regular(25, 0, 25, name='xaxis', label='CMS_th1x')
                # print(histo)
                # print(histo.to_numpy()[0])
                if len(np.argwhere(histo.to_numpy()[0]==0.))>0:
                    xRange = np.min(np.argwhere(histo.to_numpy()[0]==0.))
                else: xRange = len(histo.values())
                # print(histo.values()[:xRange-1])
                # print(histo.values()[:xRange])
                sim_histos.append(histo)

                sim_colors.append(proc_looks[proc.split(";")[0]]["color"])
                sim_labels.append(proc_looks[proc.split(";")[0]]["label"])
                # print(histo)
                # print(proc.split(";")[0])
            # print(xRange)
            cat = category.split(";")[0]
            fig, ax = plt.subplots(3,1,height_ratios=[3,1,1], figsize=(6,6),sharex=True)
            hep.cms.label("Private Work", data=False, lumi=26.67,year="2022postEE", ax=ax[0],com=13.6)
            # print(sim_histos)
            hep.histplot(sim_histos[::], stack=True, histtype="fill", ax=ax[0], label=sim_labels, color=sim_colors)      
            # print(tot_histo.variances())  
            # print(tot_histo.values()/sum(sim_histos))
            # print(tot_histo.values()/sum([his.values() for his in sim_histos]))
            # print(category)
            hep.histplot(np.ones(xRange), yerr=np.sqrt(tot_histo.values()[:xRange])/tot_histo.values()[:xRange], histtype="errorbar", color="black", ax=ax[1])
            ratio_syst_unc = tot_histo.variances()[:xRange]/tot_histo.values()[:xRange]/2
            ax[1].fill_between(x=0.5+np.array(range(xRange)),step="mid",facecolor="gold", y1=np.ones(xRange)-ratio_syst_unc, y2=np.ones(xRange)+ratio_syst_unc,edgecolor="yellow",linewidth=0.0,label="sys.")
            ax[0].text(0.05, 0.95, cat.split("EE_")[-1], transform=ax[0].transAxes, fontsize=14, verticalalignment='top', bbox=None)
            ax[0].set_xlim([0, xRange])
            # ax[0].set_xlim([0, xRange])
            if logscale: 
                ax[0].set_ylim([0.05, 16*np.max(tot_histo.values())])
                ax[0].set_yscale("log")
            else: 
                ax[0].set_ylim([0., 1.6*np.max(tot_histo.values())])
            ax[0].set_xlabel(None)
            ax[0].set_ylabel("Counts")
            ax[0].legend(ncol=3, loc='upper right')

            ax[1].set_ylim([0.5, 1.5])
            ax[1].set_xlim([0, xRange])
            ax[1].set_xlabel(None)
            ax[1].set_ylabel("Data/MC")
            ax[1].axhline(y=1, xmin=0, xmax=12, color="red",linestyle="--")

            sigHisto = category_dir[category]["total_signal;1"].to_hist()
            bkgHisto = category_dir[category]["total_background;1"].to_hist()
            signi = sigHisto.values()[:xRange]/np.sqrt(bkgHisto.values()[:xRange])
            # print(xRange)
            hep.histplot((signi, np.linspace(0,xRange,xRange+1)), histtype="step", ax=ax[2], color="red")     
            ax[2].set_xlabel("Bin")
            ax[2].set_ylabel("s/sqrt(b)")
            # plt.legend()
            plt.tight_layout(pad=0.1)
            if logscale:
                plt.savefig(filePath+f"plot_log_{pre_post_str}_{cat}.pdf")
            else:
                plt.savefig(filePath+f"plot_{pre_post_str}_{cat}.pdf")
                # pre_post_str = ""+pre_post_str
            print("Plotting " + cat)
            # print(filePath+f"plot_log_{pre_post_str}_{cat}.pdf")
            # plt.savefig(filePath+f"plot_{pre_post_str}_{cat}.pdf")
            plt.close("all")


        # break
    # break

        # print()