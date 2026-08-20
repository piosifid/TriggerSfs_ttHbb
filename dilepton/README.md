# Dileptonic Channel — Trigger Scale Factors

Trigger SF measurement for the dileptonic (ee / eμ / μμ) channel of the ttH(bb) Run 3 analysis, built on [PocketCoffea](https://github.com/PocketCoffea/PocketCoffea). Uses a tag-and-probe method with the MET trigger as reference.

## Pipeline (run in this order)

### 1. Correlation systematic — must run first

`correlation.py` is a PocketCoffea `Configurator` config that measures how correlated the
primary di-lepton trigger is with the MET reference trigger (categories: both/onlyDL/onlyMET/neither/all
per flavor) — a bias check for the tag-and-probe method. Run it via the PocketCoffea runner, then
process its `.coffea` output with `Correlation_Calc.ipynb` to get a correlation fraction per
year/category.

That fraction has to be manually entered into `params/plotting_style.yaml`, under the
`plotting_style.correlation.<year>.<category>` keys, **before** step 3 — `trigger_efficiency.py`
loads this yaml as its config, and `sf_json_export.py` reads the correlation fraction straight out
of it to build the `corr` uncertainty component. If you skip this, `corr` silently defaults to 0.

*(Note: as of now, the `2024` values in that block are identical to 2022/2023 — worth confirming
that's intentional and not a carried-over placeholder.)*

### 2. Object/event selection (shared code, not a run step itself)

- `Base_processor.py` — common object preselection (good electrons/muons/jets/b-jets).
- `workflow.py` — processor classes `ttHbb_Run2` / `ttHbb_Run3` / `semileptonicTriggerProcessor`;
  builds the dilepton pair, sorts leptons by pT, computes b-jet pair kinematics (mbb, ΔR/Δη/Δφ).
- `custom_cut.py` / `custom_function.py` — dileptonic preselection, per-flavor (ee/em/mm)
  selection, and the MET/njets/NPV threshold cuts used for systematic splitting.

### 3. Histogram production

One PocketCoffea `Configurator` config per flavor channel:

| Config | Flavor | Primary trigger |
|---|---|---|
| `Uncertainty_cfg_DE.py` | ee | DoubleEle |
| `Uncertainty_cfg_DM.py` | μμ | DoubleMuon |
| `Uncertainty_cfg_EM.py` | eμ | MuonEG |

Each defines pass/fail tag-and-probe categories against the MET reference trigger, plus categories
split by MET/njets/NPV (for envelope systematics). Run each via the PocketCoffea runner to produce
a `.coffea` histogram file.

### 4. Efficiency & SF computation — requires multiple runs per flavor

`trigger_efficiency.py` (CLI) loads a `.coffea` file and, via the `EfficiencyMap` class in
`plot_efficiency.py`, computes data/MC efficiency and SF (`= eff_data / eff_mc`) per category,
makes plots, and for 2D maps calls `sf_json_export.py` to bundle nominal SF + stat/era/MET-envelope/
njets-envelope/NPV-envelope/correlation uncertainty components into one "rich" JSON per category.

Which uncertainty components actually get computed depends on a hardcoded function list near the
bottom of the file:

    for function in [
        plot_efficiency_maps,             # nominal SF + stat uncertainty (always keep active)
      # plot_efficiency_maps_splitMET,    # MET envelope
      # plot_efficiency_maps_splitNJets,  # njets envelope
      # plot_efficiency_maps_splitNPV,    # NPV envelope
      # plot_efficiency_maps_spliteras,   # era uncertainty
    ]:

Getting the full uncertainty breakdown requires three separate runs per flavor, each with a
different subset of that list uncommented, copying `.npy` files between them. The exact commands
are spelled out in the "How to run" section below.

### 5. Final combination

`make_trigger_sf.py` combines the three flavor-channel rich JSONs (ee/eμ/μμ) into one
correctionlib JSON: a single correction with inputs `(lep_flav, pt_leading, pt_trailing, variation)`,
where `variation` selects among `nominal`, `statUp/Down`, `eraUp/Down`, `metUp/Down`, `njetsUp/Down`,
`npvUp/Down`, `corrUp/Down`, `totalUp/Down`. Which variations end up available depends entirely on
what's present in the input rich JSON — there's currently no option to choose a subset.

### 6. Applied downstream

`custom_weights_DL.py`'s `SF_trigger_DL` evaluates the final correctionlib JSON as an event weight
in the main ttHbb analysis — `evaluate(lep_flav, pt_leading, pt_trailing, variation)`, matching the
single-correction-with-`variation`-input shape that `make_trigger_sf.py` produces.

## Other files

- `hist_manager.py`, `custom_histograms.py` — histogram/axis definitions used by the configs above.
- `lumi.py` — per-year/era integrated luminosity values (pb⁻¹), used for era-weighted uncertainty
  and lumi normalization.
- `systematics.py` — small helper functions for combining uncertainty components in quadrature.
- `plot_options.py` — per-year/category y-axis plot ranges for efficiency plots.
- `tools/rich_to_correctionlib.py`, `tools/combine_corrections.py` — purpose unclear / possibly an
  earlier or alternate approach to the rich-JSON-to-correctionlib conversion; not confirmed as part
  of the current workflow.
- `params/sf_json_export.py` — appears to be an older copy of the top-level `sf_json_export.py`;
  likely stale.
- `datasets/`, `params/` — dataset JSON definitions and PocketCoffea parameter YAMLs (object
  preselection, triggers per year, lepton/jet calibration, executor/Dask scheduler options,
  plotting style, including the `correlation` block described in step 1).

## How to run — command reference

*(draft — flags not yet fully confirmed against your actual usage)*

### Step 1 — Correlation systematic (once per year, before anything else)

```bash
pocket_coffea run --cfg correlation.py -o out_corr_2024 ...
```

Then open `Correlation_Calc.ipynb`, set `coffea_path = "out_corr_2024/output_all.coffea"`, run it,
and copy the resulting correlation fraction into `params/plotting_style.yaml` under
`plotting_style.correlation.2024.<DoubleEle_pass / DoubleMu_pass / EleMu_pass>`.

### Step 2 — Histogram production (one run per flavor)

```bash
pocket_coffea run --cfg Uncertainty_cfg_DE.py -o out_ee_hist   ...
pocket_coffea run --cfg Uncertainty_cfg_DM.py -o out_mumu_hist ...
pocket_coffea run --cfg Uncertainty_cfg_EM.py -o out_emu_hist  ...
```

### Step 3 — Efficiency/SF computation (three passes per flavor)

Repeat this whole block once per flavor (`ee`, `mumu`, `emu`), swapping the input `.coffea` file
and output directory names each time. Shown here for `ee`:

```bash
# 3a. Edit trigger_efficiency.py: uncomment ONLY `plot_efficiency_maps_spliteras`
#     in the `for function in [...]:` list near the bottom of the file, comment out the rest.
python trigger_efficiency.py --cfg params/plotting_style.yaml \
    -o out_ee_era -i out_ee_hist/output_all.coffea --save_plots
# -> writes out_ee_era/trigger_efficiency/{histname}__era__{cat}.npy

# 3b. Edit trigger_efficiency.py again: uncomment `plot_efficiency_maps_splitMET`,
#     `plot_efficiency_maps_splitNJets`, and `plot_efficiency_maps_splitNPV` together,
#     comment out `plot_efficiency_maps_spliteras`.
python trigger_efficiency.py --cfg params/plotting_style.yaml \
    -o out_ee_env -i out_ee_hist/output_all.coffea --save_plots
# -> writes out_ee_env/trigger_efficiency/{histname}__env_{met,njets,npv}__{cat}.npy

# 3c. Copy the .npy files from both passes into the folder the final pass will read from.
mkdir -p out_ee_final/trigger_efficiency
cp out_ee_era/trigger_efficiency/*__era__*.npy      out_ee_final/trigger_efficiency/
cp out_ee_env/trigger_efficiency/*__env_*.npy       out_ee_final/trigger_efficiency/

# 3d. Edit trigger_efficiency.py one more time: comment out ALL the split functions,
#     leave only `plot_efficiency_maps` active.
python trigger_efficiency.py --cfg params/plotting_style.yaml \
    -o out_ee_final -i out_ee_hist/output_all.coffea --save_plots --overwrite
# -> reads the copied .npy files and writes the final rich JSON:
#    out_ee_final/trigger_efficiency/{histname}__complete.json
```

Do the same 3a–3d sequence for `mumu` (using `out_mumu_hist/output_all.coffea`) and `emu`
(using `out_emu_hist/output_all.coffea`).

### Step 4 — Combine into the final correctionlib JSON

```bash
python make_trigger_sf.py \
    out_ee_final/trigger_efficiency/lepton_pt_both__complete.json \
    out_emu_final/trigger_efficiency/lepton_pt_both__complete.json \
    out_mumu_final/trigger_efficiency/lepton_pt_both__complete.json \
    -o sf_trigger_DL_2024.json \
    --name sf_trigger_DL_2024 \
    --hist-label lepton_pt_both_2024
```

A couple of things filled in with placeholders/best guesses that should be double-checked: the
exact `--cfg` value for `trigger_efficiency.py` (using `params/plotting_style.yaml` directly here —
confirm that's a complete, valid config on its own, or whether it needs merging with other yaml
files first via `-op`), and the rich-JSON output filename pattern (`{histname}__complete.json`
comes from `PerVariableAccumulator.save()`, named after whichever histogram variable is used for
the final SF — `lepton_pt_both` is a guess, confirm that's the right one).
