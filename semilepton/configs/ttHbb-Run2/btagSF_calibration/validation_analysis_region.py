print('''
______  _                 _____ ______               _  _  _                  _    _               
| ___ \| |               /  ___||  ___|             | |(_)| |                | |  (_)              
| |_/ /| |_  __ _   __ _ \ `--. | |_      ___  __ _ | | _ | |__   _ __  __ _ | |_  _   ___   _ __  
| ___ \| __|/ _` | / _` | `--. \|  _|    / __|/ _` || || || '_ \ | '__|/ _` || __|| | / _ \ | '_ \ 
| |_/ /| |_| (_| || (_| |/\__/ /| |     | (__| (_| || || || |_) || |  | (_| || |_ | || (_) || | | |
\____/  \__|\__,_| \__, |\____/ \_|      \___|\__,_||_||_||_.__/ |_|   \__,_| \__||_| \___/ |_| |_|
                    __/ |                                                                          
                   |___/                                                                           


''')
'''Script to extract the btagSF calibration and plot the shapes comparison.
The script works on histograms with (sample,category,year) axes and it expect the following
categories to be present:
- no_btagSF: nominal shapes
- btagSF:  btagSF from bpog applied
- btagSF_calib: additional calibration applied (for the validation only).

N.B. NO btag requirements must be applied to extract the shapes used for this calibration.
The 2D variables used to extract the SF can be speficied in the options.

The SF is exported in correctionlib json format. 
'''

from multiprocessing import Pool
from functools import partial
import numpy as np
import awkward as ak
import hist
from itertools import *
from coffea.util import load
import os

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import mplhep as hep
hep.style.use("CMS")
#hep.style.use(hep.style.ROOT)

from pocket_coffea.utils.plot_functions import plot_shapes_comparison

import argparse

parser = argparse.ArgumentParser(description="Extract btagSF calibration and validate it with plots")
parser.add_argument("-i","--input", type=str, required=True, help="Input coffea files with shapes")
parser.add_argument("-o","--output", type=str, required=True, help="Output folder")
parser.add_argument("-v","--validate", action="store_true", help="Use this switch to plot validation shapes")
parser.add_argument("-c","--compute", action="store_true", help="Use this switch to compute the SF")
parser.add_argument("-j","--workers", type=int, default=8, help="Number of workers")
parser.add_argument("--sf-hist", type=str, help="Histogram to be used for SF computation", default="Njet_Ht")
args = parser.parse_args()

os.makedirs(args.output, exist_ok=True)
output = load(args.input)
output_variables = output['variables']

variables_to_plot = [
    'jets_Ht', "nJets", "nBJets",
    "jet_pt_1",# "jet_eta_1", #"jet_btagDeepFlavB_1",
    "jet_pt_2",# "jet_eta_2", #"jet_btagDeepFlavB_2",
    "jet_pt_3",# "jet_eta_3", #"jet_btagDeepFlavB_3",
    "jet_pt_4",# "jet_eta_4", #"jet_btagDeepFlavB_4",
]

#samples = list(output_variables["nJets"].keys())
samples = ["ttHTobb"]

years = list(output["datasets_metadata"]['by_datataking_period'])

variations = list(list(output_variables["nJets"][samples[0]].values())[0].axes["variation"]) 
print(variations)

#print(samples)
print(years)

if args.compute:
    # Plot only shapes with and without btagSF and compute the SF
    jobs = [ ]
    for sample, year, variation, variable in product(samples, years, variations, variables_to_plot):
        print(sample, year, variation)
        shapes = [
            (sample, 'no_btagSF', year, variation, "no btag SF"),
            (sample, 'btagSF', year, variation, "btag SF"),
        ]
        jobs.append((shapes, sample, year, variation, variable, output_variables))
        
    def f(x):
        shapes, sample, year, variation, variable, histo = x
        return plot_shapes_comparison(histo, var=variable, shapes=shapes,
                       ylog=True,lumi_label=f"{sample} {year} {variation}",
                       outputfile=os.path.join(args.output, f"{variable}_{sample}_{year}_{variation}.png"))
    
    with Pool(processes=args.workers) as pool:
        pool.map(f,jobs)
        pool.close()
        
    # Compute the SF in one go
    for year in years:
        ratios = [ ]
        for sample in samples:
            print("Computing SF for sample: ", sample)
            datasets = output_variables[f"{args.sf_hist}"][sample].keys()
            datasets_by_year = list(filter(lambda x : x.endswith(year), datasets))
            A = sum({k :val for k, val in output_variables[f"{args.sf_hist}"][sample].items() if k in datasets_by_year}.values())
            w_num, syst, x, y = A['no_btagSF',:,:,:].to_numpy()
            num_var = A['no_btagSF',:,:,:].variances()
            w_denom,  syst, x, y = A['btagSF', :,:,:].to_numpy()
            denom_var = A['no_btagSF', :,:,:].variances()
            #breakpoint()

            ratio= np.where( (w_denom>0)&(w_num>0),
                            w_num/w_denom,
                            1.) 
            ratio_err =  np.where( (w_denom>0)&(w_num>0),
                                np.sqrt((1/w_denom)**2 * num_var + (w_num/w_denom**2)**2 * denom_var),
                                0.)
            ratios.append((ratio, ratio_err))

        sample_axis = hist.axis.StrCategory(samples, name="Sample", label="Sample")
        sfhist = hist.Hist(sample_axis,A.axes[1],A.axes[2],A.axes[3], data=np.stack([r[0] for r in ratios]))
        sfhist_err = hist.Hist(sample_axis,A.axes[1],A.axes[2],A.axes[3], data=np.stack([r[1] for r in ratios]))

        # Exporting it to correctionlib
        import correctionlib, rich
        import correctionlib.convert
        # without a name, the resulting object will fail validation
        sfhist.name = "btagSF_norm_correction"
        sfhist.label = "out"
        clibcorr = correctionlib.convert.from_histogram(sfhist, flow="clamp")
        clibcorr.description = "SF to correct the overall normalization after the application of btagSF weights"
        
        # set overflow bins behavior (default is to raise an error when out of bounds)
        
        #for sample_cat in clibcorr.data.content:
        #    for year_cat in sample_cat.value.content:
        #        year_cat.value.flow = "clamp"


        cset = correctionlib.schemav2.CorrectionSet(
            schema_version=2,
            description="btagSF normalization corrections",
            corrections=[clibcorr],
        )
        rich.print(cset)

        with open(f"{args.output}/btagSF_calibrationSF_{year}.json", "w") as fout:
            fout.write(cset.json(exclude_unset=True))


    #Plotting the scale factor for each sample/year
    for sample, year, variation in product(samples, years, variations):
        print(f"Plotting the SF for {sample} {year} {variation}")
        fig,( ax,ay) = plt.subplots(1, 2, figsize=(18, 7), dpi=100)
        plt.subplots_adjust(wspace=0.3)
        
        ax.set_title(f"{sample} {year} {variation}")
        I = hep.hist2dplot(sfhist[sample, variation, :,:], ax=ax, cmap="cividis", cbarextend=True)
        ax.set_xlabel("N jets")
        ax.set_ylabel("Jet $H_T$")

        ay.set_title("stat. error")
        I = hep.hist2dplot(sfhist_err[sample, variation, :,:], ax=ay, cmap="cividis", cbarextend=True)
        ay.set_xlabel("N jets")
        ay.set_ylabel("Jet $H_T$")

        fig.savefig(f"{args.output}/plot_SFoutput_{sample}_{year}_{variation}.png")
        fig.savefig(f"{args.output}/plot_SFoutput_{sample}_{year}_{variation}.pdf")


######################################################
if args.validate:
    jobs = [ ]
        
    for sample, year, variation, variable in product(samples, years, variations, variables_to_plot):
        print(sample, year, variation)
        shapes = [
            (sample, 'no_btagSF', year, variation, "no btag SF"),
            (sample, 'btagSF', year, variation, "btag SF"),
            (sample, 'btagSF_calib', year, variation, "btag SF calibrated"),
            (sample, 'btagSF_calib_ttsplit', year, variation, "btag SF calibrated tt split"),
        ]
        jobs.append((shapes, sample, year, variation, variable, output_variables))
        
    def f(x):
        os.makedirs(os.path.join(args.output, x[4]), exist_ok=True)
        shapes, sample, year, variation, variable, histo = x
        return plot_shapes_comparison(histo, var=variable, shapes=shapes,
                       ylog=True,lumi_label=f"{sample} {year} {variation}",
                       outputfile=os.path.join(args.output, f"{variable}/{variable}_{sample}_{year}_{variation}_calibrated.png"))
    
    with Pool(processes=args.workers) as pool:
        pool.map(f,jobs)
        pool.close()
