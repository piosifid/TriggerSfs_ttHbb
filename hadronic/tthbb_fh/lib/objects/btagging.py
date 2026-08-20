import numpy as np
import awkward as ak
import correctionlib
import correctionlib.schemav2 as cs
import hist

# Jet flavor labels used in correctionlib efficiency maps
_FLAVORS = [0, 4, 5]  # udsg, c, b
_FLAVOR_LABEL = {0: "udsg", 4: "c", 5: "b"}

# Binning used for efficiency histograms
_ABSETA_EDGES = [0, 1.305, 2.5]
_PT_EDGES = [20., 30., 50., 70., 100., 140., 200., 300., 600., 1000.]

# Dictionary mapping NanoAOD btag algorithm names to the corresponding keys in the correctionlib CorrectionSet
correctionlib_keys = {
    "btagUParTAK4B" : "UParTAK4",
    "btagPNetB" : "particleNet",
    "btagRobustParTAK4B" : "robustParticleTransformer",
    "btagDeepFlavB" : "deepJet"
}

def compute_btagging_efficiency(
        jets: ak.Array,
        btag_algo: str | list,
        working_points: dict,
    ) -> correctionlib.CorrectionSet:
    '''
    Core function: computes the per-jet btagging efficiency for a given set of working points.
    For each WP, the efficiency is computed as a function the jet flavor, absolute eta, and pt.
    The jets array is used to fill a 2D histogram of (abseta, pt) for each flavor category (b, c, light).
    The efficiency is then extracted as the ratio of jets passing the WP to the total number of jets in each (abseta, pt) bin.
    The function returns a correctionlib.CorrectionSet object that can be used to evaluate the efficiency for any given jet flavor, abseta, and pt.
    The CorrectionSet will contain one correction key for each tagger in btag_algo (if it's a list) or for the single tagger (if it's a string).
    The axes of the correction will be "wp", "flav", "abseta", and "pt".
    The signature of the correction should be efficiency_map.evaluate(wp, jetflav, jetabseta, jetpt)

    Args:
        jets: awkward array of jet collection, must contain fields "pt", "eta", "hadronFlavour", and the btag discriminator(s) specified in btag_algo, as well
            as boolean pass mask fields for each WP if working_points is a list (e.g. "btagUParTAK4B_L" for the "L" WP of the "btagUParTAK4B" discriminator).
        btag_algo: str or list of str, NanoAOD branch name(s) for the btag discriminator(s), e.g. "btagUParTAK4B" or ["btagUParTAK4B", "btagPNetB"]
        working_points: dict mapping of WP name (e.g. "L", "M", "T") to discriminator threshold value

    Returns:
        correctionlib.CorrectionSet object containing the efficiency maps for the specified btag algorithm(s) and working points.
    '''
    if isinstance(btag_algo, str):
        btag_algos = [btag_algo]
    else:
        btag_algos = list(btag_algo)

    # Sort working_points by increasing threshold (loosest to tightest)
    working_points = dict(sorted(working_points.items(), key=lambda item: item[1]))

    corrections = []

    for algo in btag_algos:
        # Flatten jet quantities
        jetpt_flat = ak.to_numpy(ak.flatten(jets["pt"]))
        jetabseta_flat = np.abs(ak.to_numpy(ak.flatten(jets["eta"])))
        jetflav_flat = ak.to_numpy(ak.flatten(jets["hadronFlavour"]))
        jetdisc_flat = ak.to_numpy(ak.flatten(jets[algo]))

        # For each WP build efficiency as a function of flavor, abseta, pt
        # Structure: Category[wp] -> Category[flav] -> Binning[abseta] -> Binning[pt] -> float
        wp_content = []
        for wp in working_points:
            # Practical design choice (consistent with the docstring):
            # The `working_points` parameter is a dict of WP (e.g. "L", "M", "T") to discriminator threshold value.

            if isinstance(working_points, dict):
                threshold = working_points[wp]
                pass_mask = jetdisc_flat > threshold
            else:
                raise ValueError(
                    f"Cannot determine WP threshold for '{wp}': working_points must be a dict "
                    f"mapping WP name -> threshold, or jets must contain a field '{algo}_{wp}'."
                )

            flav_content = []
            for flav in _FLAVORS:
                flav_mask = jetflav_flat == flav

                jetpt_f = jetpt_flat[flav_mask]
                jetabseta_f = jetabseta_flat[flav_mask]
                pass_f = pass_mask[flav_mask]

                # Build 2D histograms: total and passing
                h_total = hist.Hist(
                    hist.axis.Variable(_ABSETA_EDGES, name="abseta"),
                    hist.axis.Variable(_PT_EDGES, name="pt"),
                )
                h_pass = hist.Hist(
                    hist.axis.Variable(_ABSETA_EDGES, name="abseta"),
                    hist.axis.Variable(_PT_EDGES, name="pt"),
                )
                h_total.fill(abseta=jetabseta_f, pt=jetpt_f)
                h_pass.fill(abseta=jetabseta_f[pass_f], pt=jetpt_f[pass_f])

                total_vals = h_total.values()  # shape (n_eta, n_pt)
                pass_vals = h_pass.values()

                # Efficiency: avoid division by zero; bins with no jets get efficiency 0
                with np.errstate(divide="ignore", invalid="ignore"):
                    eff_vals = np.where(total_vals > 0, pass_vals / total_vals, 0.0)

                # Build innermost pt Binning nodes for each abseta bin
                abseta_content = []
                for ieta in range(len(_ABSETA_EDGES) - 1):
                    pt_bin_content = [float(eff_vals[ieta, ipt]) for ipt in range(len(_PT_EDGES) - 1)]
                    pt_binning = cs.Binning.parse_obj({
                        "nodetype": "binning",
                        "input": "pt",
                        "edges": list(_PT_EDGES),
                        "content": pt_bin_content,
                        "flow": "clamp",
                    })
                    abseta_content.append(pt_binning)

                eta_binning = cs.Binning.parse_obj({
                    "nodetype": "binning",
                    "input": "abseta",
                    "edges": list(_ABSETA_EDGES),
                    "content": abseta_content,
                    "flow": "clamp",
                })

                flav_content.append({"key": int(flav), "value": eta_binning})

            wp_content.append({
                "key": wp,
                "value": cs.Category.parse_obj({
                    "nodetype": "category",
                    "input": "flav",
                    "content": flav_content,
                })
            })

        correction = cs.Correction.parse_obj({
            "version": 1,
            "name": f"{correctionlib_keys.get(algo, algo)}_efficiency",
            "description": (
                f"MC b-tagging efficiency for {algo}. "
                "Axes: wp (string), flav (int: 0=udsg, 4=c, 5=b), "
                "abseta (float), pt (float)."
            ),
            "inputs": [
                {"name": "wp",      "type": "string",  "description": "Working point: L, M, T, XT, XXT"},
                {"name": "flav",    "type": "int",     "description": "Jet hadron flavor: 0=udsg, 4=c, 5=b"},
                {"name": "abseta",  "type": "real",    "description": "Jet |eta|"},
                {"name": "pt",      "type": "real",    "description": "Jet pt [GeV]"},
            ],
            "output": {"name": "efficiency", "type": "real", "description": "MC b-tagging efficiency"},
            "data": cs.Category.parse_obj({
                "nodetype": "category",
                "input": "wp",
                "content": wp_content,
            }),
        })
        corrections.append(correction)

    cset = cs.CorrectionSet.parse_obj({
        "schema_version": 2,
        "description": "MC b-tagging efficiency maps",
        "corrections": corrections,
    })
    # Return the compiled (evaluable) CorrectionSet
    return correctionlib.CorrectionSet.from_string(cset.model_dump_json(exclude_unset=True))

def validate_efficiency_map(efficiency_map : correctionlib.Correction) -> None:
    '''
    Validates that efficiency_map is compatible with the expected call signature:
        efficiency_map.evaluate(wp, jetflav, jetabseta, jetpt)
    where wp is a string, jetflav is an int, and jetabseta and jetpt are floats (reals).

    Args:
        efficiency_map: object to validate, expected to be a correctionlib.Correction
            with inputs [string, int, real, real].

    Raises:
        TypeError: if efficiency_map has no callable evaluate() method or no inputs attribute.
        ValueError: if the number or types of inputs are incompatible with the expected signature.
    '''
    if not callable(getattr(efficiency_map, "evaluate", None)):
        raise TypeError(
            "efficiency_map must have a callable 'evaluate' method. "
            f"Got object of type {type(efficiency_map).__name__!r} with no such method."
        )

    inputs = getattr(efficiency_map, "inputs", None)
    if inputs is None:
        raise TypeError(
            "efficiency_map has no 'inputs' attribute. "
            "Expected a correctionlib.Correction object."
        )

    # `flav` may be encoded as either int or real depending on how the map was built
    allowed_types = [{"string"}, {"int", "real"}, {"real"}, {"real"}]
    expected_names = ["wp", "flav", "abseta", "pt"]

    if len(inputs) != len(allowed_types):
        name = getattr(efficiency_map, "name", "<unknown>")
        raise ValueError(
            f"efficiency_map '{name}' has {len(inputs)} input(s), "
            f"expected {len(allowed_types)}. "
            f"Required signature: evaluate(wp: string, flav: int|real, abseta: real, pt: real)."
        )

    for i, (inp, allowed, exp_name) in enumerate(zip(inputs, allowed_types, expected_names)):
        if inp.type not in allowed:
            name = getattr(efficiency_map, "name", "<unknown>")
            raise ValueError(
                f"efficiency_map '{name}': input #{i} ('{inp.name}') "
                f"has type '{inp.type}', expected one of {sorted(allowed)} "
                f"(for positional argument '{exp_name}')."
            )


