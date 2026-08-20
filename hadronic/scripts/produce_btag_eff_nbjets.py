import os
from coffea.util import load
import hist
import correctionlib
import correctionlib.convert
import correctionlib.schemav2 as schema
import numpy as np
np.seterr(divide='ignore', invalid='ignore')
import json
import yaml
import argparse
import matplotlib.pyplot as plt
import mplhep as hep
plt.style.use([hep.cms.style.ROOT])
from pocket_coffea.utils.plot_utils import COLOR_ALIASES
localdir = os.path.dirname(os.path.abspath(__file__))

CMS_orange = COLOR_ALIASES["CMS_orange"]
CMS_blue   = COLOR_ALIASES["CMS_blue"]
CMS_red    = COLOR_ALIASES["CMS_red"]
CMS_purple = COLOR_ALIASES["CMS_purple"]
CMS_light_blue = COLOR_ALIASES["CMS_light_blue"]

# Jet flavor labels used in correctionlib efficiency maps
_FLAVORS = [0, 4, 5]  # udsg, c, b
_FLAVOR_LABEL = {0: "udsg", 4: "c", 5: "b"}


def rename_axis(ax, new_name):
    """Return a copy of ax with a new name. Flow is disabled because correctionlib handles clamping."""
    if isinstance(ax, hist.axis.IntCategory):
        return hist.axis.IntCategory([int(v) for v in ax.centers], name=new_name, label=new_name)
    else:
        # Variable preserves exact edges for both Regular and Variable source axes.
        # underflow/overflow disabled: shape matches values() and correctionlib clamps instead.
        return hist.axis.Variable(ax.edges, name=new_name, label=new_name,
                                  underflow=False, overflow=False)


def set_flow_recursive(node, flow="clamp"):
    """Recursively set flow on every Binning/MultiBinning node in a correctionlib data tree."""
    if hasattr(node, 'flow'):
        node.flow = flow
    if hasattr(node, 'content'):
        for item in node.content:
            if hasattr(item, 'value') and hasattr(item.value, 'nodetype'):
                set_flow_recursive(item.value, flow)
            elif hasattr(item, 'nodetype'):
                set_flow_recursive(item, flow)


def compute_btag_eff(input_filename, config, output_dir, cat="baseline", var="nominal"):

    if not os.path.exists(input_filename):
        raise RuntimeError("Input file " + input_filename + " does not exist!")
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    efficiencies = {}

    input_file = load(input_filename)
    years = list(input_file["datasets_metadata"]['by_datataking_period'])

    with open(config, "r") as f:
        params = yaml.safe_load(f)

    jet_hist = params["jet_hist"]
    sample_groups = params["sample_groups"]
    # correctionlib_keys: {hist_axis_name: correctionlib_input_name}
    # e.g. {"pt": "pt", "eta": "abseta", "flav": "flav"}
    correctionlib_keys = params["correctionlib_keys"]
    # Axis in the histogram that encodes the number of true b-jets;
    # it becomes the CorrectionSet key instead of an input variable.
    nbjet_axis_name = params["nbjet_axis"]

    # Desired correctionlib input order after wp: flav, abseta, pt
    cl_input_order = ["flav", "abseta", "pt"]
    # Reverse mapping: correctionlib name -> histogram axis name
    cl_to_hist = {v: k for k, v in correctionlib_keys.items()}

    for year in years:

        print("Producing btagging efficiencies for " + year)

        btag_algorithm = params["btag_algorithm"][year]
        # bjet_hists is a dict {wp: hist_name}, e.g. {"L": "bjets_..._L_...", ...}
        bjet_hists = params["bjet_hists"][btag_algorithm]
        available_samples = list(input_file["datasets_metadata"]['by_datataking_period'][year].keys())

        efficiencies[year] = {}
        bjet_hists_by_sample_group = {}
        jet_hists_by_sample_group = {}

        # Accumulate histograms grouped by sample_group
        for sample_group, sample_names_list in sample_groups.items():
            bjet_hists_by_sample_group[sample_group] = {}
            jet_hists_by_sample_group[sample_group] = {}
            for sample_name in sample_names_list:
                if sample_name not in available_samples:
                    raise RuntimeError(
                        f"Sample {sample_name} not found in histograms.\n"
                        f"Available samples: {available_samples}"
                    )

                # b-tagged jet histograms (one per WP)
                for wp, bjet_hist_name in bjet_hists.items():
                    if bjet_hist_name not in input_file["variables"]:
                        raise RuntimeError(
                            f"bjet histogram {bjet_hist_name} not found in input file.\n"
                            f"Available histograms: {list(input_file['variables'].keys())}"
                        )
                    for dataset, h in input_file["variables"][bjet_hist_name][sample_name].items():
                        if dataset.endswith(year):
                            h_bjet = h[{'cat': cat, 'variation': var}]
                            if bjet_hist_name not in bjet_hists_by_sample_group[sample_group]:
                                bjet_hists_by_sample_group[sample_group][bjet_hist_name] = h_bjet
                            else:
                                bjet_hists_by_sample_group[sample_group][bjet_hist_name] += h_bjet

                # inclusive jet histogram (denominator)
                if jet_hist not in input_file["variables"]:
                    raise RuntimeError(
                        f"jet histogram {jet_hist} not found in input file.\n"
                        f"Available histograms: {list(input_file['variables'].keys())}"
                    )
                for dataset, h in input_file["variables"][jet_hist][sample_name].items():
                    if dataset.endswith(year):
                        h_jet = h[{'cat': cat, 'variation': var}]
                        if jet_hist not in jet_hists_by_sample_group[sample_group]:
                            jet_hists_by_sample_group[sample_group][jet_hist] = h_jet
                        else:
                            jet_hists_by_sample_group[sample_group][jet_hist] += h_jet

        # Build one CorrectionSet for all sample groups
        correction_set_collection = []
        for sample_group in sample_groups.keys():
            efficiencies[year][sample_group] = {}

            n_jet_full = jet_hists_by_sample_group[sample_group][jet_hist]
            nbjet_ax = n_jet_full.axes[nbjet_axis_name]
            # Use bin edges (lower edges) instead of bin centers for naming
            nbjet_vals = [int(nbjet_ax.edges[i]) for i in range(len(nbjet_ax.edges)-1)]

            for i_nb, nbjet_val in enumerate(nbjet_vals):
                # Slice the denominator at this true-b-jet multiplicity using index
                n_jet_sliced = n_jet_full[{nbjet_axis_name: i_nb}]
                current_axis_names = [ax.name for ax in n_jet_sliced.axes]

                # Build one CategoryItem per WP; inner data node covers (flav, abseta, pt)
                wp_category_items = []
                for wp, bjet_hist_name in bjet_hists.items():
                    if bjet_hist_name not in bjet_hists_by_sample_group[sample_group]:
                        raise RuntimeError(
                            f"bjet histogram {bjet_hist_name} not found for sample group {sample_group}"
                        )

                    n_bjet_sliced = bjet_hists_by_sample_group[sample_group][bjet_hist_name][
                        {nbjet_axis_name: i_nb}
                    ]

                    assert n_bjet_sliced.values().shape == n_jet_sliced.values().shape, (
                        f"Shape mismatch between bjet histogram '{bjet_hist_name}' "
                        f"{n_bjet_sliced.values().shape} and jet histogram '{jet_hist}' "
                        f"{n_jet_sliced.values().shape} for sample group '{sample_group}', "
                        f"nbjet={nbjet_val}. Both histograms must have identical binning."
                    )

                    # set to one if nan (0/0) to avoid issues in correctionlib; these bins should be ignored since they correspond to zero jets
                    efficiency = np.where(n_jet_sliced.values() != 0, np.divide(n_bjet_sliced.values(), n_jet_sliced.values()), 1)
                    
                    # Reorder axes to (flav, abseta, pt) and rename to correctionlib names
                    new_axes = [
                        rename_axis(n_jet_sliced.axes[cl_to_hist[cl_name]], cl_name)
                        for cl_name in cl_input_order
                    ]
                    perm = [current_axis_names.index(cl_to_hist[cl_name]) for cl_name in cl_input_order]
                    eff_reordered = np.transpose(efficiency, perm)

                    eff_hist = hist.Hist(*new_axes, data=eff_reordered, name="efficiency", label="efficiency")

                    # Convert to correctionlib; extract the data node to nest inside the wp Category
                    temp_correction = correctionlib.convert.from_histogram(eff_hist)
                    set_flow_recursive(temp_correction.data)

                    wp_category_items.append(schema.CategoryItem(key=wp, value=temp_correction.data))

                # Correction signature: eff.evaluate(wp, flav, abseta, pt)
                # wp is prepended; remaining inputs come from the last temp_correction
                correction_inputs = [
                    schema.Variable(name="wp", type="string", description="Working point (L, M, T)"),
                ] + list(temp_correction.inputs)

                correction = schema.Correction(
                    name=f"{sample_group}_{btag_algorithm}_{nbjet_val}b",
                    description=(
                        f"Btagging efficiency for {sample_group} samples with {nbjet_val} "
                        f"true b-jets using {btag_algorithm}"
                    ),
                    version=1,
                    inputs=correction_inputs,
                    output=schema.Variable(name="efficiency", type="real",
                                           description="b-tagging efficiency"),
                    data=schema.Category(
                        nodetype="category",
                        input="wp",
                        content=wp_category_items,
                    ),
                )
                correction_set_collection.append(correction)

            efficiencies[year][sample_group] = correction_set_collection

        btag_eff_correction_set = schema.CorrectionSet(
            schema_version=2,
            description=f"btagging efficiencies for {year}",
            corrections=correction_set_collection,
        )

        json_file = json.loads(btag_eff_correction_set.json(exclude_unset=True))
        subfolder = os.path.join(output_dir, "btag_efficiencies", year)
        os.makedirs(subfolder, exist_ok=True)
        filename = os.path.join(subfolder, f"btag_efficiencies_{btag_algorithm}_{year}.json")
        print(f"Saving btagging efficiencies to {filename}")
        with open(filename, "w") as fout:
            fout.write(json.dumps(json_file, indent=2))

    return efficiencies


def plot_1D_btag_efficiencies(efficiency_hists, config, year, output_dir):

    with open(config, "r") as f:
        params = yaml.safe_load(f)
    sample_groups = params["sample_groups"]
    btag_algorithm = params["btag_algorithm"][year]
    legend_loc = [2, 2, 3]
    colors  = [CMS_orange, CMS_blue, CMS_red, CMS_purple, CMS_light_blue]

    nb = 0
    for sample_group in sample_groups.keys():
        hists = {} 
        # Returns list of schema.Correction objects
        eff_corrs = efficiency_hists[year][sample_group]
        
        for corr in eff_corrs:
            ntrue_bjets = corr.name
            # Only plot corrections that belong to the current sample_group
            if not ntrue_bjets.startswith(sample_group + "_"):
                continue
            # skip nb=0 (usually the first key if sorted or starting with 0b)
            if ntrue_bjets.endswith("_0b"): 
                continue
            
            # Extract number of b-jets from name (e.g., "ttH_UParTAK4_1b" -> 1)
            nb_str = ntrue_bjets.split("_")[-1].replace("b", "")
            try:
                nb = int(nb_str)
            except ValueError:
                nb = ntrue_bjets
                
            print(f"Plotting efficiencies for {ntrue_bjets}")
   
            for item in corr.data.content:  # loop over wp (L, M, T)
                wp = item.key
                mb = item.value
                flav_edges, eta_edges, pt_edges = mb.edges

                values = np.array(mb.content).reshape(
                    len(flav_edges)-1,
                    len(eta_edges)-1,
                    len(pt_edges)-1
                )
                hists[wp] = {
                "values": values,
                "pt_edges": np.array(pt_edges),
                "eta_edges": np.array(eta_edges),
                "flav_edges": np.array(flav_edges),
                }
            
            # Loop over jet flavors
            for flav in range((len(hists[wp]["flav_edges"])-1)):
                # Loop over eta bins
                for i_eta in range(len(hists[wp]["eta_edges"])-1):
                    
                    f,ax=plt.subplots()
                    
                    eta_low = hists[wp]["eta_edges"][i_eta]
                    eta_high = hists[wp]["eta_edges"][i_eta+1]
                    ax_title = "$|\eta^{jet}|$ $\in$ "+"$[${},{}$]$".format(eta_low, eta_high)
               
                    for i, wp in enumerate(hists.keys()):
                        # Ensure pt_edges is a numpy array for slicing and arithmetic
                        p_edges = hists[wp]["pt_edges"]
                        # Remove the first pT bin (first edge and its corresponding value)
                        p_edges = p_edges[1:]
                        bWidth = (p_edges[1:] - p_edges[:-1]) / 2
                        x_data = p_edges[:-1] + bWidth
                        label = "{}, wp {}".format(sample_group,wp)
                        y_data = hists[wp]["values"][flav, i_eta, 1:]
                        # print(f"DEBUG: WP={wp}, flav={flav}, i_eta={i_eta}")
                        # print(f"DEBUG: x_data shape: {np.shape(x_data)}, y_data shape: {np.shape(y_data)}")
                        ax.errorbar(
                            x_data, 
                            y_data, 
                            xerr = bWidth, 
                            label = label,
                            marker = 'o',
                            markersize = 10,
                        #fillstyle = "none",
                        color = colors[i]
                        )
                        ax.set_ylim((0,1.))
                        ax.set_xlim((15.,500.))
                        ax.set_ylabel("Efficiency")
                        ax.set_xlabel(r"$p_T^{jet}$ [GeV]")
                        ax.legend(fontsize=18, loc=legend_loc[flav])

                    legend = ax.get_legend()
                    
                    # Get the actual legend font size with fallback
                    if legend and legend.get_texts():
                        legend_fontsize = legend.get_texts()[0].get_fontsize()
                    else:
                        legend_fontsize = 14  # fallback value, slightly smaller for safety

                    # Create text content
                    text_content = f"{sample_group} events\n{_FLAVOR_LABEL[_FLAVORS[flav]].replace('-', ' ')}\n{btag_algorithm}\n{nb} true b-jets"
                    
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
                    
                    subfolder = os.path.join(output_dir, "btag_efficiencies", year)
                    os.makedirs(subfolder, exist_ok=True)
                    filename_plot = os.path.join(subfolder, f"btaggingEfficiency_{sample_group}_{year}_{btag_algorithm}_{nb}b_{_FLAVOR_LABEL[_FLAVORS[flav]]}_eta_{eta_low:.3f}_{eta_high:.3f}.png")
                    print(f"Saving btagging efficiency control plot to {filename_plot}")
                    plt.savefig(filename_plot, dpi=300)
                    plt.close()

def plot_2D_efficiency_map(efficiency_hists, config, year, output_dir):
    with open(config, "r") as f:
        params = yaml.safe_load(f)
    sample_groups = params["sample_groups"]
    btag_algorithm = params["btag_algorithm"][year]
    legend_loc = [2, 2, 3]
    colors  = [CMS_orange, CMS_blue, CMS_red, CMS_purple, CMS_light_blue]

    for sample_group in sample_groups.keys():
        hists = {} 
        # Returns list of schema.Correction objects
        eff_corrs = efficiency_hists[year][sample_group]

        for corr in eff_corrs:
            ntrue_bjets = corr.name
            # Only plot corrections that belong to the current sample_group
            if not ntrue_bjets.startswith(sample_group + "_"):
                continue

            # skip nb=0 (usually the first key if sorted or starting with 0b)
            if ntrue_bjets.endswith("_0b"): 
                continue

            # Extract number of b-jets from name (e.g., "ttH_UParTAK4_1b" -> 1)
            nb_str = ntrue_bjets.split("_")[-1].replace("b", "")
            try:
                nb = int(nb_str)
            except ValueError:
                nb = ntrue_bjets
                
            print(f"Plotting efficiencies for {ntrue_bjets}")
   
            for item in corr.data.content:  # loop over wp (L, M, T)
                wp = item.key
                mb = item.value
                flav_edges, eta_edges, pt_edges = mb.edges
                
                values = np.array(mb.content).reshape(
                    len(flav_edges)-1,
                    len(eta_edges)-1,
                    len(pt_edges)-1
                )
                hists[wp] = {
                    "values": values,
                    "pt_edges": np.array(pt_edges),
                    "eta_edges": np.array(eta_edges),
                    "flav_edges": np.array(flav_edges),
                }

            n_wps = len(hists.keys())
            for flav_idx in range(len(flav_edges)-1):
                flavor = _FLAVOR_LABEL[_FLAVORS[flav_idx]]
                fig, axes = plt.subplots(1, n_wps, figsize=(16, 6), squeeze=False)
                
                for wp_idx, wp in enumerate(hists.keys()):
                    ax = axes[0, wp_idx]
                    efficiency_map = hists[wp]["values"][flav_idx, :, :]
                    pt_edges = hists[wp]["pt_edges"]
                    eta_edges = hists[wp]["eta_edges"]

                    im = ax.imshow(
                        efficiency_map.T,
                        extent=[pt_edges[0], pt_edges[-1], eta_edges[0], eta_edges[-1]],
                        aspect='auto',
                        origin='lower',
                        cmap='plasma',
                        vmin=0,
                        vmax=1,
                        interpolation='nearest'
                    )

                    ax.set_xlabel(r'$p_T^{jet}$ [GeV]', fontsize=12)
                    ax.set_ylabel(r'$|\eta^{jet}|$', fontsize=12)
                    ax.set_title(f'{sample_group}, WP {wp}', fontsize=14)
                    ax.set_xlim(pt_edges[0], pt_edges[-1])
                    ax.set_ylim(eta_edges[0], eta_edges[-1])

                    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
                    cbar.set_label('Efficiency', rotation=270, labelpad=12, fontsize=11, y=0.6)

                fig.suptitle(f"{sample_group} - {year} - {btag_algorithm} - {flavor} - {nb} true b-jets", fontsize=18)
                plt.tight_layout(rect=[0, 0, 1, 0.98])
                save_folder = os.path.join(output_dir, "btag_efficiencies", year, "plots_2D")
                os.makedirs(save_folder, exist_ok=True)
                fig.savefig(
                    os.path.join(save_folder, f"btaggingEfficiencies_2D_{sample_group}_{year}_{btag_algorithm}_{flavor}_{nb}b.png"),
                    dpi=300
                )
                plt.close()


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description='Produce b-tagging efficiencies')
    parser.add_argument("-i", "--input",  type=str, required=True, help='Coffea input file')
    parser.add_argument("-o", '--outputdir', type=str, required=True, help='Path to output directory')
    parser.add_argument('-cfg',  type=str, required=True, help='yaml file containing the sample groups and the btag histograms')
    parser.add_argument('--cat', type=str, required=False, default="baseline", help='Category to use to produce btagging efficiencies')
    parser.add_argument('--var', type=str, required=False, default="nominal", help='Variation to use to produce btagging efficiencies')
    parser.add_argument('--plot', action='store_true', help='Produce control plots of the btagging efficiencies')
    parser.add_argument('--year', type=str, nargs='*', default=None, help='Year(s) to process (e.g., 2022_preEE, 2022_postEE, 2023_preBPix, 2023_postBPix). If not specified, process all Run3 years.')
    args = parser.parse_args()

    efficiencies_hists = compute_btag_eff(args.input, args.cfg, args.outputdir, args.cat, args.var)
    
    if args.plot:
        years_to_plot = args.year if args.year else efficiencies_hists.keys()
        for year in years_to_plot:
            print(f"Producing control plots for btagging efficiencies for {year}")
            plot_1D_btag_efficiencies(efficiencies_hists, args.cfg, year, args.outputdir)
            #plot_2D_efficiency_map(efficiencies_hists, args.cfg, year, args.outputdir)