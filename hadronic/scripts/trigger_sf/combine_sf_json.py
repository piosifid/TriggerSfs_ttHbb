"""
combine_sf_json.py
------------------
Combines per-category trigger SF JSONs (produced by trigger_efficiency.py)
into a single correctionlib JSON file with an integer n_b axis.

Input:  one JSON per n_b category, e.g.:
          sf_trigger_j6pt_vs_HT_2024_FH_1b_pass.json    -> n_b = 1
          sf_trigger_j6pt_vs_HT_2024_FH_2b_pass.json    -> n_b = 2
          sf_trigger_j6pt_vs_HT_2024_FH_3b_pass.json    -> n_b = 3
          sf_trigger_j6pt_vs_HT_2024_FH_4b_pass.json    -> n_b = 4 (>=4b)

The inclusive (FH_pass) category is intentionally NOT included in the
combined JSON.

Output: a single JSON with the following correction objects:
          sf_trigger_FH                    -> nominal SF
          sf_trigger_FH_statUp/statDown     -> stat variation
          sf_trigger_FH_eraUp/eraDown       -> data-taking era variation
          sf_trigger_FH_JESUp/JESDown       -> AK4 JES_Total variation
          sf_trigger_FH_JERUp/JERDown       -> AK4 JER variation
          sf_trigger_FH_totalUp/totalDown   -> combined (stat (+) era (+) corr (+) JES (+) JER)
                                               added in quadrature (Method A: JES and JER
                                               treated as independent terms, AK8 dropped
                                               since it has zero effect on this analysis)

The correlation uncertainty (corr) is NOT given its own up/down variation
(it has no associated 2D shape, only a flat per-category scalar read from
plotting_style.yaml's `correlation` block) -- it is only folded into the
combined total uncertainty.

The n_b axis uses integer binning:
  edges = [0.5, 1.5, 2.5, 3.5, 4.5]
  1 = exactly 1 b-jet
  2 = exactly 2 b-jets
  3 = exactly 3 b-jets
  4 = at least 4 b-jets

The two physics axes (HT and 6th jet pT) are taken directly from the
per-category JSONs and must be identical across all categories.

Usage:
  python combine_sf_json.py -i /path/to/correction_maps/ -o sf_trigger_FH_combined.json \
         --year 2024 --plotting_style /path/to/plotting_style.yaml
"""

import os
import json
import argparse
import numpy as np
import yaml


# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------
parser = argparse.ArgumentParser(description="Combine per-category FH trigger SF JSONs into a single 3D correctionlib JSON")
parser.add_argument("-i", "--inputdir",  required=True, type=str, help="Directory containing the per-category SF JSONs")
parser.add_argument("-o", "--outputfile", required=True, type=str, help="Output JSON file path")
parser.add_argument("--year", required=True, type=str, help="Data-taking year (e.g. 2024)")
parser.add_argument("--plotting_style", required=True, type=str,
                     help="Path to the plotting_style.yaml containing the 'correlation' block")
args = parser.parse_args()


# ---------------------------------------------------------------------------
# Map from n_b integer value to input JSON filename suffix
# (inclusive / FH_pass is intentionally excluded)
# ---------------------------------------------------------------------------
NB_MAP = {
    1: "FH_1b_pass",
    2: "FH_2b_pass",
    3: "FH_3b_pass",
    4: "FH_4b_pass",
}

# Integer binning edges for the n_b axis (1..4 only)
NB_EDGES = [0.5, 1.5, 2.5, 3.5, 4.5]

# Variations that exist as their own 2D shapes in the per-category JSONs
# and that we want to keep as standalone correction objects for transparency.
# (AK8 JES/JER are intentionally dropped: they have zero effect on this
# analysis since FH only uses AK4 jets.)
SEPARATE_VARIATIONS = {
    "statUp":   "sf_trigger_FH_statUp",
    "statDown": "sf_trigger_FH_statDown",
    "eraUp":    "sf_trigger_FH_eraUp",
    "eraDown":  "sf_trigger_FH_eraDown",
    "AK4PFPuppi_JES_TotalUp":   "sf_trigger_FH_JESUp",
    "AK4PFPuppi_JES_TotalDown": "sf_trigger_FH_JESDown",
    "AK4PFPuppi_JERUp":   "sf_trigger_FH_JERUp",
    "AK4PFPuppi_JERDown": "sf_trigger_FH_JERDown",
}


# ---------------------------------------------------------------------------
# Helper: load correlation fractions from plotting_style.yaml
# ---------------------------------------------------------------------------
def load_correlation_fractions(yaml_path, year, cat_suffixes):
    """
    Reads the 'correlation' block from plotting_style.yaml and returns a
    dict {cat_suffix: corr_frac} where corr_frac = |1 - alpha|.
    Missing entries default to 0.0.
    """
    with open(yaml_path) as f:
        raw_cfg = yaml.safe_load(f)

    # The correlation block may be nested under a top-level 'plotting_style'
    # key (as in the PocketCoffea parameters file structure), or it may be
    # at the top level directly -- handle both.
    style_cfg = raw_cfg.get("plotting_style", raw_cfg) if isinstance(raw_cfg, dict) else raw_cfg
    correlation_block = style_cfg.get("correlation", {})
    year_block = correlation_block.get(str(year), correlation_block.get(year, {})) or {}
    normalized = {k.strip().lower(): v for k, v in year_block.items()}

    corr_fracs = {}
    for cat_suffix in cat_suffixes:
        key = cat_suffix.strip().lower()
        if key in normalized:
            corr_fracs[cat_suffix] = abs(1.0 - float(normalized[key]))
        else:
            print(f"  [WARNING] No correlation entry for '{cat_suffix}' in {yaml_path}; using 0.0")
            corr_fracs[cat_suffix] = 0.0
    return corr_fracs


# ---------------------------------------------------------------------------
# Helper: load a single per-category JSON and extract content for a given
# variation key (e.g. "nominal", "statUp", "statDown", "eraUp", ...)
# ---------------------------------------------------------------------------
def load_variation(inputdir, year, cat_suffix, variation_key):
    """
    Load the SF content array for a given category and variation.
    Also returns the HT edges and pT(j6) edges.
    """
    filename = f"sf_trigger_j6pt_vs_HT_{year}_{cat_suffix}.json"
    filepath = os.path.join(inputdir, filename)
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"Input file not found: {filepath}")

    with open(filepath) as f:
        data = json.load(f)

    # The correction is the first (and only) entry in 'corrections'
    correction = data["corrections"][0]

    # Navigate: data -> category node -> find the key matching variation_key
    category_node = correction["data"]
    assert category_node["nodetype"] == "category", "Expected category node at top level"

    for entry in category_node["content"]:
        if entry["key"] == variation_key:
            multibinning = entry["value"]
            ht_edges  = multibinning["edges"][0]
            pt6_edges = multibinning["edges"][1]
            content   = multibinning["content"]
            return np.array(content), ht_edges, pt6_edges

    raise KeyError(f"Variation '{variation_key}' not found in {filepath}")


# ---------------------------------------------------------------------------
# Helper: build one correction object for a single variation key
# (nominal, statUp, statDown, eraUp, eraDown, JES..., JER...)
# ---------------------------------------------------------------------------
def build_correction(inputdir, year, variation_key, corr_name, corr_description):
    """
    Build a single correctionlib correction object for the given variation.
    The n_b axis uses integer binning; for each n_b bin the content is a
    2D multibinning node (HT x pT_j6).
    """
    ht_edges_ref  = None
    pt6_edges_ref = None
    nb_contents   = []  # one multibinning node per n_b value

    for nb_val in sorted(NB_MAP.keys()):
        cat_suffix = NB_MAP[nb_val]
        content, ht_edges, pt6_edges = load_variation(inputdir, year, cat_suffix, variation_key)

        # Verify all categories have the same binning
        if ht_edges_ref is None:
            ht_edges_ref  = ht_edges
            pt6_edges_ref = pt6_edges
        else:
            assert ht_edges == ht_edges_ref,  f"HT edges mismatch for {cat_suffix}"
            assert pt6_edges == pt6_edges_ref, f"pT(j6) edges mismatch for {cat_suffix}"

        # Build the 2D multibinning node for this n_b bin
        nb_contents.append({
            "nodetype": "multibinning",
            "inputs":   ["events.JetGood_Ht", "JetGood.pt"],
            "edges":    [ht_edges_ref, pt6_edges_ref],
            "content":  content.tolist(),
            "flow":     "clamp"
        })

    correction_obj = _wrap_nb_binning(corr_name, corr_description, nb_contents)
    return correction_obj


# ---------------------------------------------------------------------------
# Helper: build the combined total uncertainty correction
# (stat (+) era (+) corr (+) JES_Total (+) JER, added in quadrature -- Method A)
# ---------------------------------------------------------------------------
def build_total_correction(inputdir, year, corr_fracs, direction, corr_name, corr_description):
    """
    direction: "Up" or "Down"
    For each n_b category and bin:
        total_unc = sqrt(stat_diff^2 + era_diff^2 + corr_frac^2 + JES_diff^2 + JER_diff^2)
        result    = nominal + total_unc   (if direction == "Up")
        result    = nominal - total_unc   (if direction == "Down")
    """
    assert direction in ("Up", "Down")
    sign = +1.0 if direction == "Up" else -1.0

    ht_edges_ref  = None
    pt6_edges_ref = None
    nb_contents   = []

    for nb_val in sorted(NB_MAP.keys()):
        cat_suffix = NB_MAP[nb_val]

        nominal, ht_edges, pt6_edges = load_variation(inputdir, year, cat_suffix, "nominal")
        stat_up, _, _  = load_variation(inputdir, year, cat_suffix, "statUp")
        era_up, _, _   = load_variation(inputdir, year, cat_suffix, "eraUp")
        jes_up, _, _   = load_variation(inputdir, year, cat_suffix, "AK4PFPuppi_JES_TotalUp")
        jer_up, _, _   = load_variation(inputdir, year, cat_suffix, "AK4PFPuppi_JERUp")

        nominal = np.asarray(nominal, dtype=float)
        stat_diff = np.abs(np.asarray(stat_up, dtype=float) - nominal)
        era_diff  = np.abs(np.asarray(era_up,  dtype=float) - nominal)
        jes_diff  = np.abs(np.asarray(jes_up,  dtype=float) - nominal)
        jer_diff  = np.abs(np.asarray(jer_up,  dtype=float) - nominal)
        corr_diff = np.full_like(nominal, corr_fracs[cat_suffix])

        total_unc = np.sqrt(
            stat_diff**2 + era_diff**2 + corr_diff**2 + jes_diff**2 + jer_diff**2
        )
        total_unc = np.nan_to_num(total_unc, nan=0.0, posinf=0.0, neginf=0.0)

        result = nominal + sign * total_unc

        if ht_edges_ref is None:
            ht_edges_ref  = ht_edges
            pt6_edges_ref = pt6_edges
        else:
            assert ht_edges == ht_edges_ref,  f"HT edges mismatch for {cat_suffix}"
            assert pt6_edges == pt6_edges_ref, f"pT(j6) edges mismatch for {cat_suffix}"

        nb_contents.append({
            "nodetype": "multibinning",
            "inputs":   ["events.JetGood_Ht", "JetGood.pt"],
            "edges":    [ht_edges_ref, pt6_edges_ref],
            "content":  result.tolist(),
            "flow":     "clamp"
        })

    return _wrap_nb_binning(corr_name, corr_description, nb_contents)


# ---------------------------------------------------------------------------
# Helper: wrap a list of per-n_b 2D multibinning nodes into the full
# correctionlib correction object with the n_b integer binning on top
# ---------------------------------------------------------------------------
def _wrap_nb_binning(corr_name, corr_description, nb_contents):
    return {
        "name":        corr_name,
        "description": corr_description,
        "version":     1,
        "inputs": [
            {
                "name":        "n_bjets",
                "type":        "int",
                "description": "Number of b-tagged jets: 1=1b, 2=2b, 3=3b, 4=>=4b"
            },
            {
                "name":        "events.JetGood_Ht",
                "type":        "real",
                "description": "H_T [GeV]"
            },
            {
                "name":        "JetGood.pt",
                "type":        "real",
                "description": "6th Jet pT [GeV]"
            }
        ],
        "output": {
            "name": "out",
            "type": "real"
        },
        "data": {
            "nodetype": "binning",
            "input":    "n_bjets",
            "edges":    NB_EDGES,
            "content":  nb_contents,
            "flow":     "clamp"
        }
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
print(f"Building combined FH trigger SF JSON for year {args.year}")
print(f"Input directory: {args.inputdir}")
print("Inclusive (FH_pass / n_b=0) category is EXCLUDED from this combination.")

corr_fracs = load_correlation_fractions(args.plotting_style, args.year, list(NB_MAP.values()))
print(f"Correlation fractions: {corr_fracs}")

corrections = []

# --- nominal SF ---
print("  Processing: nominal")
corrections.append(build_correction(
    args.inputdir, args.year,
    variation_key   = "nominal",
    corr_name       = "sf_trigger_FH",
    corr_description= f"FH trigger SF nominal; n_b-routed (1=1b,2=2b,3=3b,4=ge4b); year={args.year}"
))

# --- all individual variations, kept separate for transparency ---
for variation_key, corr_name in SEPARATE_VARIATIONS.items():
    print(f"  Processing: {variation_key}")
    corrections.append(build_correction(
        args.inputdir, args.year,
        variation_key    = variation_key,
        corr_name        = corr_name,
        corr_description = f"FH trigger SF {variation_key}; n_b-routed; year={args.year}"
    ))

# --- combined total uncertainty (stat (+) era (+) corr (+) JES (+) JER, quadrature) ---
print("  Processing: totalUp")
corrections.append(build_total_correction(
    args.inputdir, args.year, corr_fracs, direction="Up",
    corr_name        = "sf_trigger_FH_totalUp",
    corr_description = (f"FH trigger SF totalUp = nominal + sqrt(stat^2 + era^2 + corr^2 + "
                         f"JES_Total^2 + JER^2); AK8 dropped (zero effect); n_b-routed; year={args.year}")
))

print("  Processing: totalDown")
corrections.append(build_total_correction(
    args.inputdir, args.year, corr_fracs, direction="Down",
    corr_name        = "sf_trigger_FH_totalDown",
    corr_description = (f"FH trigger SF totalDown = nominal - sqrt(stat^2 + era^2 + corr^2 + "
                         f"JES_Total^2 + JER^2); AK8 dropped (zero effect); n_b-routed; year={args.year}")
))

# Assemble the full CorrectionSet
cset = {
    "schema_version": 2,
    "description":    f"FH trigger efficiency SF, year={args.year}",
    "corrections":    corrections
}

# Write output
with open(args.outputfile, "w") as fout:
    json.dump(cset, fout, indent=2)

print(f"\nSaved combined SF JSON to: {args.outputfile}")
