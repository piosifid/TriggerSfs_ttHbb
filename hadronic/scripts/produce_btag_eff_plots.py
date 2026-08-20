import os
from coffea.util import load
import hist
import correctionlib
import correctionlib.convert
import numpy as np
np.seterr(divide='ignore', invalid='ignore')
import json
import rich
import argparse
import matplotlib.pyplot as plt
from matplotlib.ticker import (MultipleLocator, AutoMinorLocator)
import mplhep as hep
from pocket_coffea.utils.plot_utils import COLOR_ALIASES

CMS_orange = COLOR_ALIASES["CMS_orange"]
CMS_blue   = COLOR_ALIASES["CMS_blue"]
CMS_red    = COLOR_ALIASES["CMS_red"]
CMS_purple = COLOR_ALIASES["CMS_purple"]
CMS_light_blue = COLOR_ALIASES["CMS_light_blue"]

plt.style.use([hep.cms.style.ROOT])

def plotBtagEffiControl(sampleGroup, bJetHistNames, histos, bTaggingAlgorithm, year):
    histo = histos[0]
    flavors = ["light-jets","c-jets","b-jets"]
    legend_loc = [2, 2, 3]
    colors  = [CMS_orange, CMS_blue, CMS_red, CMS_purple, CMS_light_blue]
    legend_fontsize = 18
    # Loop over jet flavors
    for flav in range(len(histo.axes[2].centers)):
        # Loop over eta bins
        for i in range(len(histo.axes[1].edges)-1):
            f,ax=plt.subplots()
            eta_low = histo.axes[1].edges[i]
            eta_high = histo.axes[1].edges[i+1]
            ax_title = "$|\eta^{jet}|$ $\in$ "+"$[${},{}$]$".format(
                eta_low, eta_high
            )
            ax.set_title(ax_title)
            for iwp, bjethist_name in enumerate(bJetHistNames):
                working_point = bjethist_name.split("_")[2]
                #histo_id = iwp #j*len(bjethist_name)+iwp
                histo = histos[iwp]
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
                    color = colors[iwp],
                )
                #plots.append(ax)
                ax.set_ylim((0,1.))
                ax.set_xlim((15.,500.))
                ax.set_ylabel("Efficiency")
                ax.set_xlabel(r"$p_T^{jet}$ [GeV]")
                ax.legend(fontsize=legend_fontsize, loc=legend_loc[flav])
            # Add textbox with sample and algorithm info
            legend = ax.get_legend()
            
            # Get the actual legend font size with fallback
            if legend and legend.get_texts():
                legend_fontsize = legend.get_texts()[0].get_fontsize()
            else:
                legend_fontsize = 14  # fallback value, slightly smaller for safety
            
            # Create text content
            text_content = f"{sampleGroup} events\n{flavors[flav].replace('-', ' ')}\n{bTaggingAlgorithm}"
            
            # Determine textbox position (opposite of legend) with safer margins
            if legend_loc[flav] == 1:  # upper right -> textbox upper left
                ax.text(0.05, 0.95, text_content,
                        transform=ax.transAxes, fontsize=legend_fontsize,
                        verticalalignment='top', horizontalalignment='left')
            elif legend_loc[flav] == 2:  # upper left -> textbox upper right
                ax.text(0.95, 0.95, text_content,
                        transform=ax.transAxes, fontsize=legend_fontsize,
                        verticalalignment='top', horizontalalignment='right')
            elif legend_loc[flav] == 3:  # lower left -> textbox lower right
                ax.text(0.95, 0.05, text_content,
                        transform=ax.transAxes, fontsize=legend_fontsize,
                        verticalalignment='bottom', horizontalalignment='right')
            elif legend_loc[flav] == 4:  # lower right -> textbox lower left
                ax.text(0.05, 0.05, text_content,
                        transform=ax.transAxes, fontsize=legend_fontsize,
                        verticalalignment='bottom', horizontalalignment='left')
            # Add more cases for other legend positions if needed
            else:
                raise NotImplementedError("Legend position not implemented for textbox placement.")
            subfolder = os.path.join(outPath, "btag_efficiencies", year, "plots")
            os.makedirs(subfolder, exist_ok=True)
            filename_plot = os.path.join(subfolder, f"btaggingEfficiency_{sampleGroup}_{year}_{btaggingAlgorithm}_{flavors[flav]}_eta_{eta_low:.3f}_{eta_high:.3f}.png")
            print(f"Saving btagging efficiency control plot to {filename_plot}")
            plt.savefig(filename_plot, dpi=300)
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

def produceBtagEfficiencies(outPath, histCategoryToUse, sampleGroups, bjetHistNames, jetHistName, btaggingAlgorithm, only_year=None, produceControlPlots=False):
    
    histCollection = bjetHistNames + [jetHistName]

    # Reading in config and parameters to obtain year
    filename = "output_all.coffea"
    if not os.path.exists(os.path.join(outPath, filename)):
        raise RuntimeError("File "+os.path.join(outPath, filename)+" does not exist!")
    inputFile = load(os.path.join(outPath, filename))
    years = list(inputFile["datasets_metadata"]['by_datataking_period']) 

    for year in years:
        if only_year is not None and year not in only_year:
            print(f"Skipping year {year} as it is not in the specified list {only_year}")
            continue
        print("Producing btagging sfs for " + year)
        # Reading in jet Histograms
        
        for jetHistVar in histCollection: # different jet collections (btaggedJets for each wp, jetsTotal)
            for sampleGroup in sampleGroups.keys(): # groupings of samples to calculate efficiencies for
                tempHistColl = []
                for sampleName in sampleGroups[sampleGroup]["sampleNames"]:
                    if not sampleName in inputFile["variables"][jetHistVar]:
                        raise RuntimeError(f"Sample {sampleName} not found in histograms for {jetHistVar}.\nAvailable samples: {list(inputFile['variables'][jetHistVar].keys())}")
                    for subsample, inputHist in inputFile["variables"][jetHistVar][sampleName].items():
                        # Sum histograms belonging to a certain year
                        if subsample.endswith(year):
                            nominalHist = inputHist[{'cat':histCategoryToUse, 'variation':'nominal'}]
                            tempHistColl.append(nominalHist*inputFile["sum_genweights"][subsample])
                if len(tempHistColl) == 0:
                    raise RuntimeError(f"No histograms found for {jetHistVar} in sample group {sampleGroup} with samples {sampleGroups[sampleGroup]['sampleNames']} for year {year}")
                sampleGroups[sampleGroup]["hists"][jetHistVar] = sum(tempHistColl) # sum samples in each sample group


        # Calculating Efficiency and creating correction sets

        correction_set_collection = []
        if produceControlPlots:
            effiHistos = []
        for sampleGroup in sampleGroups.keys():
            if not jetHistName in sampleGroups[sampleGroup]["hists"]:
                raise RuntimeError(f"Histogram {jetHistName} not found in sample group {sampleGroup}")
            nJetsTotalHist = sampleGroups[sampleGroup]["hists"][jetHistName]

            for bJetHistName in bjetHistNames:
                if not bJetHistName in sampleGroups[sampleGroup]["hists"]:
                    raise RuntimeError(f"Histogram {bJetHistName} not found in sample group {sampleGroup}")
                nbJetsHist = sampleGroups[sampleGroup]["hists"][bJetHistName]
                workingPoint = bJetHistName.split("_")[2]

                # Calculating btagging efficiency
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
                if produceControlPlots:
                    effiHistos.append(btagEfficiencyHisto)
                # Creating Correctionset
                cset = correctionlib.convert.from_histogram(btagEfficiencyHisto)
                cset.description = "Btagging efficiencies for "+sampleGroup+" samples using "+workingPoint+" working point"
                cset.data.flow = "clamp"
                correction_set_collection.append(cset)

            if produceControlPlots:
                plotBtagEffiControl(sampleGroup, bjetHistNames, effiHistos, btaggingAlgorithm, year)
            
        btag_effi_correction_set = correctionlib.schemav2.CorrectionSet(
            schema_version=2,
            description="btagging efficiencies",
            corrections=correction_set_collection,
        )
        # Print the correction set with rich formatting
        rich.print(btag_effi_correction_set)

        # Creating output file
        parsed_json = json.loads(btag_effi_correction_set.json(exclude_unset=True))
        # Replace null entries with zeros from "content" key
        for i, correction in enumerate(parsed_json["corrections"]):
            if "data" in correction.keys():
                for j, val in enumerate(correction["data"]["content"]):
                    if val is None:
                        parsed_json["corrections"][i]["data"]["content"][j] = 0.0

        # Check that none values are None now
        for correction in parsed_json["corrections"]:
            if "data" in correction.keys():
                for val in correction["data"]["content"]:
                    if val is None:
                        raise ValueError("Found None value in correction data content after replacement.")

        subfolder = os.path.join(outPath, "btag_efficiencies", year)
        os.makedirs(subfolder, exist_ok=True)
        filename = os.path.join(subfolder, f"btag_efficiencies_{btaggingAlgorithm}_{year}.json")
        print(f"Saving btagging efficiencies to {filename}")
        with open(filename, "w") as fout:
            fout.write(json.dumps(parsed_json, indent=2))


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description='Produce b-tagging efficiencies')
    parser.add_argument('--output-path', type=str, required=True,
                        help='Path to output directory')
    parser.add_argument('--category', type=str, required=False, default="baseline",
                        help='Category to use to produce btagging efficiencies')
    parser.add_argument('--plot', action='store_true',
                        help='Produce control plots of the btagging efficiencies')
    parser.add_argument('--year', type=str, nargs='*', default=None,
                        help='Year(s) to process (e.g., 2022_preEE, 2022_postEE, 2023_preBPix, 2023_postBPix). If not specified, process all Run3 years.')
    args = parser.parse_args()
    
    outPath = args.output_path
    histCategoryToUse = args.category

    sampleGroups = {
        "ttH" :  {
            "sampleNames" : [
                "TTH_Hto2B",
                "TTHtoNon2B"
            ],
            "hists" : {}
        },
        "QCD" :  {
            "sampleNames" : [
                "QCD"
            ],
            "hists" : {}
        },
        "ttbar" :  {
            "sampleNames" : [
                #"TTTo4Q",
                #"TTtoLNu2Q",
                #"TTTo2L2Nu",
                'TTtoLNu2Q__ttB',
                'TTtoLNu2Q__ttC',
                'TTtoLNu2Q__ttLF',
                'TTto4Q__ttB',
                'TTto4Q__ttC',
                'TTto4Q__ttLF'
            ],
            "hists" : {}
        },
        "ttbar_4FS" :  {
            "sampleNames" : [
                "TTBBto4Q_4FS"
            ],
            "hists" : {}
        },
        #"singletop" : {
        #    "sampleNames" : [
        #        "singletop"
        #    ],
        #    "hists" : {}
        #}
    }

    # Collection of histograms output with config_BtagEff_fixed_wp

    bjetHistName_v12 = {
        "btagDeepFlavB": [
            "bjets_deepJet_L_pt_eta_flav",
            "bjets_deepJet_M_pt_eta_flav",
            "bjets_deepJet_T_pt_eta_flav",
            #"bjets_deepJet_XT_pt_eta_flav",
            #"bjets_deepJet_XXT_pt_eta_flav"
            ],
        "btagPNetB": [
            "bjets_particleNet_L_pt_eta_flav",
            "bjets_particleNet_M_pt_eta_flav",
            "bjets_particleNet_T_pt_eta_flav",
            #"bjets_particleNet_XT_pt_eta_flav",
            #"bjets_particleNet_XXT_pt_eta_flav"
            ],
        "btagRobustParTAK4B": [
            "bjets_robustParticleTransformer_L_pt_eta_flav",
            "bjets_robustParticleTransformer_M_pt_eta_flav",
            "bjets_robustParticleTransformer_T_pt_eta_flav",
            #"bjets_robustParticleTransformer_XT_pt_eta_flav",
            #   "bjets_robustParticleTransformer_XXT_pt_eta_flav"
        ]
    }

    bjetHistName_v15 = {
        "btagUParTAK4B": [
            "bjets_UParTAK4_L_pt_eta_flav",
            "bjets_UParTAK4_M_pt_eta_flav",
            "bjets_UParTAK4_T_pt_eta_flav",
            #"bjets_UParTAK4_XT_pt_eta_flav",
            #"bjets_UParTAK4_XXT_pt_eta_flav"
        ]
    }

    bjetHistName = {
        "2022_preEE": bjetHistName_v12,
        "2022_postEE": bjetHistName_v12,
        "2023_preBPix": bjetHistName_v12,
        "2023_postBPix": bjetHistName_v12,
        "2024": bjetHistName_v15
    }

    jetHistName = "jets_pt_eta_flav"

    assert len(args.year) == 1, "Please specify exactly one year to process with --year argument (e.g., --year 2022_preEE)"
    year_to_process = args.year[0]
    bjetHistNames = bjetHistName[year_to_process]

    efficiencies_hists = []
    for btaggingAlgorithm, bjetHistName in bjetHistNames.items():
        eff_hist = produceBtagEfficiencies(
            outPath,
            histCategoryToUse, 
            sampleGroups, 
            bjetHistName,
            jetHistName, 
            btaggingAlgorithm,
            only_year=year_to_process,
            produceControlPlots=args.plot
        )
        efficiencies_hists.append(eff_hist)

    #plotBtagEffiMap(sampleGroups, bjetHistNames, efficiencies_hists)
