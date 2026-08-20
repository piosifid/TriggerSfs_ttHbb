from coffea.util import load
import awkward as ak
import hist
import correctionlib
import correctionlib.convert
import numpy as np
np.seterr(divide='ignore', invalid='ignore')
import json
import yaml
import os
import matplotlib.pyplot as plt
from matplotlib.ticker import (MultipleLocator, AutoMinorLocator)
import mplhep as hep
plt.style.use([hep.cms.style.ROOT])
np.seterr(divide='ignore', invalid='ignore')

def plotBtagEffiControl(sampleGroup, bJetHistNames, histos, bTaggingAlgorithm):
    histo = histos[0]
    flavors = ["light-jets","c-jets","b-jets"]
    colors  = [CMS_orange,CMS_blue,CMS_red, CMS_purple,CMS_light_blue]
    for flav in range(len(histo.axes[2].centers)):
        #plots = []
        for i in range(len(histo.axes[1].edges)-1):
            f,ax=plt.subplots() 
            ax_title = "$|\eta^{jet}|$ $\in$ "+"$[${},{}$]$".format(
                histo.axes[1].edges[i],
                histo.axes[1].edges[i+1]
            )
            ax.set_title(ax_title)
            for wp, bjethist_name in enumerate(bJetHistNames):
                working_point = bjethist_name.split("_")[2]
                #histo_id = wp #j*len(bjethist_name)+wp
                histo = histos[wp]
                bWidth = [(histo.axes[0].edges[i+1]-histo.axes[0].edges[i])/2 for i in range(len(histo.axes[0].edges)-1)]
                label = "{}, wp {}".format(sampleGroup,working_point)# if (i==0) else None
                ax.errorbar(
                    histo.axes[0].centers,
                    histo.values()[:,i,flav], 
                    xerr = bWidth, 
                    label = label,
                    marker = 'o',
                    markersize = 10,
                   #fillstyle = "none", 
                    color = colors[wp], 
                )
                #plots.append(ax)
                ax.set_ylim((0,1.))
                ax.set_xlim((15.,500.))
                ax.set_ylabel("Efficiency")
                ax.set_xlabel(r"$p_T^{jet}$ [GeV]")
                ax.legend(fontsize='18', loc='best')
            f.savefig(save_folder+"{}_btaggingEfficiency_{}_{}_{}.png".format(sampleGroup,bTaggingAlgorithm, flavors[flav],i), dpi=300)
            plt.close()

def plotBtagEffiMap(sampleGroup, bJetHistNames, efficiencies_hists):
    samples = list(sampleGroups.keys())
    flavors = ["light-jets", "c-jets", "b-jets"]
    histos = efficiencies_hists[0]

    n_samples = len(samples)
    n_flavs = len(flavors)

    pt_bins = [20., 24.8, 39.2, 63.2, 96.8, 140., 192.8, 255.2, 327.2, 408.8, 500.]
    eta_bins = [0,0.025,0.1,0.225,0.4,0.625,0.9,1.225,1.6,2.025,2.5]

    for btag_algo, btag_hist_names in bjetHistNames.items():
        n_wps = len(btag_hist_names)
        fig, axes = plt.subplots(n_samples*n_flavs, n_wps, figsize=(16,42))#(4*n_wps, 3*n_samples*n_flavs))
        for flav_idx, flavor in enumerate(flavors):
             for sample_idx, sample in enumerate(samples):
                # Calculate the actual row index
                row_idx = flav_idx * n_samples + sample_idx

                for wp_idx, hist_name in enumerate(btag_hist_names):
                    wp = hist_name.split("_")[2]    
                    ax = axes[row_idx, wp_idx]
                    histo = histos[wp_idx]

                    efficiency_map = histo.values()[:, :, flav_idx]

                    pt_edges = np.array(pt_bins)
                    eta_edges = np.array(eta_bins)

                    pt_centers = (pt_edges[:-1] + pt_edges[1:]) / 2
                    eta_centers = (eta_edges[:-1] + eta_edges[1:]) / 2

                    im = ax.imshow(efficiency_map.T, 
                                 extent=[pt_edges[0], pt_edges[-1], eta_edges[0], eta_edges[-1]],
                                 aspect='auto',
                                 origin='lower',
                                 cmap='plasma',
                                 vmin=0, vmax=1,
                                 interpolation='nearest')

                    ax.set_xlabel(r'$p_T^{jet}$ [GeV]', fontsize=14)
                    ax.set_ylabel(r'$|\eta^{jet}|$', fontsize=14)
                    ax.set_title(f'{sample}, WP {wp}', fontsize=18)
                    ax.set_xlim(pt_edges[0], pt_edges[-1])
                    ax.set_ylim(eta_edges[0], eta_edges[-1])

                    first_row = flav_idx * n_samples
                    if first_row < axes.shape[0]:
                        axes[first_row, 0].set_ylabel(f'{flavor}', fontsize=16, fontweight='bold')

                    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
                    cbar.set_label('Efficiency', rotation=270, labelpad=15, fontsize=14, y=0.6)

        plt.tight_layout()
        fig.savefig(save_folder+f"btaggingEfficiencies_{btag_algo}.png", dpi=300)
        plt.close()

def produceBtagEfficiencies(inputFileName, histCategoryToUse, sampleGroups, bjetHistNames, jetHistName, btaggingAlgorithm, produceControlPlots=False):

    histCollection = bjetHistNames + [jetHistName]

    # Reading in config and parameters to obtain year
    inputFile = load(inputFileName)
    year = list(inputFile["datasets_metadata"]['by_datataking_period'])    
    
    for jetHistVar in histCollection: # different jet collections (btaggedJets for each wp, jetsTotal)
        for sampleGroup in sampleGroups.keys(): # groupings of samples to calculated efficiencies in 
            tempHistColl = []
            for sampleName in sampleGroups[sampleGroup]["sampleNames"]:
                for subsample, inputHist in inputFile["variables"][jetHistVar][sampleName].items():
                    nominalHist = inputHist[hist.loc(histCategoryToUse), hist.loc("nominal"), :, :, :]
                    tempHistColl.append(nominalHist*inputFile["sum_genweights"][subsample])
            sampleGroups[sampleGroup]["hists"][jetHistVar] = sum(tempHistColl) # sum samples in each sample group

    # Calculating Efficiency and creating correction sets

    correction_set_collection = []
    effiHistos = []
    for sampleGroup in sampleGroups.keys():
        nJetsTotalHist = sampleGroups[sampleGroup]["hists"][jetHistName]

        for bJetHistName in bjetHistNames:
            nbJetsHist = sampleGroups[sampleGroup]["hists"][bJetHistName]
            workingPoint = bJetHistName.split("_")[2]

            # Calculating btaggin efficiency
            btagEfficiencyArray = np.divide(
                nbJetsHist.values(), 
                nJetsTotalHist.values()
            )
            btagEfficiencyHisto = hist.Hist(
                *nJetsTotalHist.axes, 
                data=btagEfficiencyArray, 
                name=sampleGroup+"_wp_"+workingPoint,
                label="btag_efficiency"
            )
            effiHistos.append(btagEfficiencyHisto)
            
            # Creating Correctionset
            cset = correctionlib.convert.from_histogram(btagEfficiencyHisto)
            cset.description = "Btagging efficiencies for "+sampleGroup+" samples using "+workingPoint+" working point"
            cset.data.flow = "clamp"
            correction_set_collection.append(cset)

    if produceControlPlots:
        plotBtagEffiControl(sampleGroups.keys(), bjetHistNames, effiHistos, btaggingAlgorithm)
        
    btag_effi_correction_set = correctionlib.schemav2.CorrectionSet(
        schema_version=2,
        description="btagging efficiencies",
        corrections=correction_set_collection,
    )

    # Creating output file
    parsed_json = json.loads(btag_effi_correction_set.json(exclude_unset=True))
    with open("btag_efficiencies_"+btaggingAlgorithm+"_"+year[0]+".json", "w") as fout:
        fout.write(json.dumps(parsed_json, indent=2))

    return effiHistos


if __name__ == "__main__":

    filename = "output_2023_postBPix.coffea"
    outPath = "/work/gbonomel/ttHbb/btagSF_Run3/multiple_wp/output_dask_4j_eff_multipleWP/"
    save_folder = '/work/gbonomel/ttHbb/btagSF_Run3/multiple_wp/output_dask_4j_eff_multipleWP/efficiency_plots/'
    histCategoryToUse = "baseline"
    input_file = outPath + filename

    sampleGroups = {
        "ttH" :  {
            "sampleNames" : [
                "TTH_Hto2B",
                "TTHtoNon2B"
            ],
            "hists" : {}
        },
        "ttbar" :  {
            "sampleNames" : [
                "TTTo2L2Nu",
                "TTToLNu2Q"
            ],
            "hists" : {}
        },
        "top" : {
            "sampleNames" : [
                "TTLL_ML_to50",
                "TTLL_ML_50",
                "TTNuNu",
                "TTLNu",
                "TTZ",
                "TWminus",
                "TWplus",
            ],
            "hists" : {}
        },
        "Vjets" : {
            "sampleNames": [
                "WJetsToLNu",
                "ZZ",
                "WW",
                "WZ",
                "DYJetsToLL",
                "DYto2L-2Jets_MLL-10to50",
                "DYto2L-2Jets_MLL-50",
            ],
            "hists" : {}
        }
    }

    bjetHistNames = {
        "btagDeepFlavB": [
            "bjets_deepJet_L_pt_eta_flav",
            "bjets_deepJet_M_pt_eta_flav",
            "bjets_deepJet_T_pt_eta_flav",
            ],
        "btagPNetB": [
            "bjets_particleNet_L_pt_eta_flav",
            "bjets_particleNet_M_pt_eta_flav",
            "bjets_particleNet_T_pt_eta_flav",
            ],
        "btagRobustParTAK4B": [
            "bjets_robustParticleTransformer_L_pt_eta_flav",
            "bjets_robustParticleTransformer_M_pt_eta_flav",
            "bjets_robustParticleTransformer_T_pt_eta_flav",
        ]
    }
    jetHistName = "jets_pt_eta_flav"

    CMS_orange = "#ffa90e"
    CMS_blue   = "#3f90da"
    CMS_red    = "#bd1f01"
    CMS_purple = "#832db6"
    CMS_light_blue = "#92dadd"
    CMS_dark_orange = "#e76300"
    CMS_grey = "#94a4a2"
    CMS_brown = "#a96b59"

    if not os.path.exists(save_folder):
        os.makedirs(save_folder)

    efficiencies_hists = []
    for btaggingAlgorithm, bjetHistName in bjetHistNames.items():
        eff_hist = produceBtagEfficiencies(
            input_file,
            histCategoryToUse, 
            sampleGroups, 
            bjetHistName, 
            jetHistName, 
            btaggingAlgorithm,
            produceControlPlots=False
        )
        efficiencies_hists.append(eff_hist)
    
    plotBtagEffiMap(sampleGroups, bjetHistNames, efficiencies_hists)