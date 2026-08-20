from coffea.util import load
import hist
import correctionlib
import correctionlib.convert
import numpy as np
np.seterr(divide='ignore', invalid='ignore')
import json
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from scipy.stats import binomtest

# ----------------------------
# Helper function for Clopper-Pearson
# ----------------------------
def clopper_pearson_eff(k, n, confidence_level=0.68):
    """Compute efficiency and 1-sigma Clopper-Pearson errors"""
    if n == 0:
        return 0.0, 0.0, 0.0
    eff = k / n
    ci = binomtest(k, n).proportion_ci(confidence_level=confidence_level, method="exact")
    err_lo = eff - ci[0]
    err_hi = ci[1] - eff
    return eff, err_lo, err_hi

# ----------------------------
# Plotting function with errors
# ----------------------------
def plotBtagEffiControl(sampleGroups, bJetHistNames, histos, err_lo_histos, err_hi_histos, bTaggingAlgorithm, outPath="./"):
    # print(histos)
    histo = histos[0]
    markers = ["1", "P", "X", "o", "2"]
    flavors = ["light-jets", "c-jets", "b-jets"]
    colors = ["#3f90da", "#ffa90e", "#bd1f01", "#94a4a2", "#832db6", "#a96b59", "#e76300", "#b9ac70"]
    sampGroupNames = list(sampleGroups)
    n_samples = len(sampleGroups)

    for flav in range(len(histo.axes[2].centers)):
        fig = plt.figure(figsize=(14.5,14))
        for i in range(len(histo.axes[1].edges)-1):
            ax = plt.subplot(4,3,i+1)
            axTitle = "$|\eta^{jet}|$ $\in$ "+"$[${},{}$]$".format(
                histo.axes[1].edges[i],
                histo.axes[1].edges[i+1]
            )
            ax.set_title(axTitle)
            for j in range(n_samples):
                for wp, bJetHistName in enumerate(bJetHistNames):
                    workingPoint = bJetHistName.split("_")[2]
                    histoId = j*len(bJetHistNames)+wp
                    histo = histos[histoId]
                    err_lo = histo.values()[:,i,flav]-err_lo_histos[histoId].values()[:,i,flav]
                    err_hi = err_hi_histos[histoId].values()[:,i,flav]-histo.values()[:,i,flav]


                    bWidth = [(histo.axes[0].edges[i+1]-histo.axes[0].edges[i])/2 for i in range(len(histo.axes[0].edges)-1)]
                    label = sampGroupNames[j]+", wp {}".format(workingPoint) if (i==0) else None

                    centered_arr = (np.arange(n_samples) - (n_samples - 1) / 2)*0.01
                    ax.set_ylim((0,1.))
                    ax.set_xlim((15.,500.))
                    ax.errorbar(
                        histo.axes[0].centers,
                        histo.values()[:,i,flav], 
                        xerr = bWidth, 
                        marker = None,
                        color = colors[j], 
                        fmt="none"
                    )
                    ax.errorbar(
                        histo.axes[0].centers-histo.axes[0].centers*centered_arr[j],
                        histo.values()[:,i,flav], 
                        yerr=[err_lo, err_hi],
                        label = label,
                        marker = markers[wp],
                        markersize = 10,
                        fillstyle = "none", 
                        color = colors[j], 
                        fmt="."
                    )
                    ax.xaxis.set_minor_locator(MultipleLocator(20))
                    ax.yaxis.set_minor_locator(MultipleLocator(0.05))
                    ax.tick_params(direction='in', which="both")
                    ax.set_ylabel("Efficiency")
                    ax.set_xlabel(r"$p_T^{jet}$ [GeV]")
        fig.legend(bbox_to_anchor=(0.64, 0.25), fontsize=16, ncol=2)
        flavText = "Jet flavor: {}\n\nBtagger: {}".format(flavors[flav], bTaggingAlgorithm)
        processText = "Process groups:\n  Top: $t\overline{t}$, ttbb, ttH(bb)\n"\
            +"  VV: WW, WZ, ZZ"
        flavTextProps = dict(boxstyle='round', facecolor="none", pad=0.6)
        fig.text(0.7, 0.17, flavText, fontsize=16, bbox=flavTextProps)
        fig.text(0.7, 0.05, processText, fontsize=16)
        plt.tight_layout(pad=0.7)
        plt.savefig(outPath+"btaggingEfficiency_{}_{}_tWsplit.pdf".format(bTaggingAlgorithm, flavors[flav]))
        plt.close(fig)

# ----------------------------
# Efficiency production function
# ----------------------------
def produceBtagEfficiencies(outPath, histCategoryToUse, sampleGroups, bjetHistNames, jetHistName, btaggingAlgorithm, produceControlPlots=False):
    histCollection = bjetHistNames + [jetHistName]

    # Load config for year
    with open(outPath+"config.json") as f:
        configDict = json.load(f)
    year = configDict["datasets"]["filesets"][configDict["datasets"]["names"][0]]["metadata"]["year"]

    # Load histograms
    inputFile = load(outPath+"output_all.coffea")
    for jetHistVar in histCollection:
        for sampleGroup in sampleGroups.keys():
            tempHistColl = []
            for sampleName in sampleGroups[sampleGroup]["sampleNames"]:
                for subsample, inputHist in inputFile["variables"][jetHistVar][sampleName].items():
                    nominalHist = inputHist[hist.loc(histCategoryToUse), hist.loc("nominal"), :, :, :]
                    tempHistColl.append(nominalHist)
            sampleGroups[sampleGroup]["hists"][jetHistVar] = sum(tempHistColl)

    correction_set_collection = []
    effiHistos = [] if produceControlPlots else None
    err_lo_Histos = [] if produceControlPlots else None
    err_hi_Histos = [] if produceControlPlots else None

    for sampleGroup in sampleGroups.keys():
        nJetsTotalHist = sampleGroups[sampleGroup]["hists"][jetHistName]

        for bJetHistName in bjetHistNames:
            nbJetsHist = sampleGroups[sampleGroup]["hists"][bJetHistName]
            workingPoint = bJetHistName.split("_")[2]

            # Nominal efficiency
            btagEfficiencyArray = np.divide(nbJetsHist.values(), nJetsTotalHist.values())

            # Create shifted up/down arrays using 1-sigma Clopper-Pearson
            eff_up_array = np.zeros_like(btagEfficiencyArray)
            eff_down_array = np.zeros_like(btagEfficiencyArray)
            it = np.ndindex(btagEfficiencyArray.shape)
            for idx in it:
                k = int(nbJetsHist.values()[idx])
                n = int(nJetsTotalHist.values()[idx])
                eff, err_lo, err_hi = clopper_pearson_eff(k, n)
                eff_up_array[idx] = min(eff + err_hi, 1.0)
                eff_down_array[idx] = max(eff - err_lo, 0.0)

            # Create Hist objects
            h_nominal = hist.Hist(*nJetsTotalHist.axes, data=btagEfficiencyArray, name=sampleGroup+"_wp_"+workingPoint+"_nominal", label="btag_efficiency")
            h_up = hist.Hist(*nJetsTotalHist.axes, data=eff_up_array, name=sampleGroup+"_wp_"+workingPoint+"_up", label="btag_efficiency_up")
            h_down = hist.Hist(*nJetsTotalHist.axes, data=eff_down_array, name=sampleGroup+"_wp_"+workingPoint+"_down", label="btag_efficiency_down")

            # Add to correction sets
            for h in [h_nominal, h_up, h_down]:
                cset = correctionlib.convert.from_histogram(h)
                cset.description = "Btagging efficiencies for "+sampleGroup+" using "+workingPoint
                cset.data.flow = "clamp"
                correction_set_collection.append(cset)

            if produceControlPlots:
                effiHistos.append(h_nominal)
                err_lo_Histos.append(h_down)
                err_hi_Histos.append(h_up)
                

    if produceControlPlots:
        plotBtagEffiControl(sampleGroups.keys(), bjetHistNames, effiHistos, err_lo_Histos, err_hi_Histos, btaggingAlgorithm, outPath)

    # Save correction set
    btag_effi_correction_set = correctionlib.schemav2.CorrectionSet(
        schema_version=2,
        description="btagging efficiencies",
        corrections=correction_set_collection,
    )

    parsed_json = json.loads(btag_effi_correction_set.json(exclude_unset=True))
    with open("btag_efficiencies_"+btaggingAlgorithm+"_"+year+".json", "w") as fout:
        fout.write(json.dumps(parsed_json, indent=2))

# ----------------------------
# Main
# ----------------------------
if __name__ == "__main__":
    outPath = "./output_2024_full/"
    histCategoryToUse = "baseline"

    sampleGroups = {
        "Top" :  {
            "sampleNames" : [
                "TTTo2L2Nu",
                "TTBBto2L2Nu",
                "TTH_Hto2B",
                "TTToLNu2Q",
                "TTBBtoLNu2Q",
                "TWto2L2Nu"
            ],
            "hists" : {}
        },
        "VV" :  {
            "sampleNames" : [
                "WWto2L2Nu",
                "WZto3LNu",
                "WZto2L2Q",
                "ZZto2L2Nu",
            ],
            "hists" :  {}
        },
        "Vjets" :  {
            "sampleNames" : [
                "DYJetsToLL",
                "WtoLNu+jets",
            ],
            "hists" :  {}
        }
    }
    sampleGroups = {
        "Top" :  {
            "sampleNames" : [
                "TTTo2L2Nu",
                "TTToLNu2Q",
                "TTBBto2L2Nu",
                "TTBBtoLNu2Q",
                "TTH_Hto2B",
            ],
            "hists" : {}
        },
        "tW" :  {
            "sampleNames" : [
                "TWto2L2Nu"
            ],
            "hists" : {}
        },
        "VV" :  {
            "sampleNames" : [
                "WWto2L2Nu",
                "WZto3LNu",
                "WZto2L2Q",
                "ZZto2L2Nu",
            ],
            "hists" :  {}
        },
        "DY+j" :  {
            "sampleNames" : [
                "DYJetsToLL",
            ],
            "hists" :  {}
        },
        "W+j" :  {
            "sampleNames" : [
                "WtoLNu+jets",
            ],
            "hists" :  {}
        }
    }
    sampleGroups = {
        "Top" :  {
            "sampleNames" : [
                "TTTo2L2Nu",
                "TTToLNu2Q",
                "TTBBto2L2Nu",
                "TTBBtoLNu2Q",
                "TTH_Hto2B",
            ],
            "hists" : {}
        },
        "tW" :  {
            "sampleNames" : [
                "TWto2L2Nu"
            ],
            "hists" : {}
        },
        "VV" :  {
            "sampleNames" : [
                "WWto2L2Nu",
                "WZto3LNu",
                "WZto2L2Q",
                "ZZto2L2Nu",
            ],
            "hists" :  {}
        },
        "V+j" :  {
            "sampleNames" : [
                "DYJetsToLL",
                "WtoLNu+jets",
            ],
            "hists" :  {}
        }
    }
    bjetHistNames = {
        "btagUParTAK4B": [
            "bjets_UParTAK4_L_pt_eta_flav",
            "bjets_UParTAK4_M_pt_eta_flav",
            "bjets_UParTAK4_T_pt_eta_flav",
            "bjets_UParTAK4_XT_pt_eta_flav",
            "bjets_UParTAK4_XXT_pt_eta_flav",
        ]
    }
    jetHistName = "jets_pt_eta_flav"

    for btaggingAlgorithm, bjetHistName in bjetHistNames.items():
        produceBtagEfficiencies(
            outPath,
            histCategoryToUse, 
            sampleGroups, 
            bjetHistName, 
            jetHistName, 
            btaggingAlgorithm,
            produceControlPlots=False
        )
