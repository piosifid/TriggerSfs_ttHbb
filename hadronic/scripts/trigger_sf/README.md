# Trigger Scale Factors — Fully Hadronic

This directory contains the scripts to compute and export trigger scale factors (SFs) for the fully hadronic channel.

All commands should be run from the **repo root**.

## Steps

### 1. Run the analysis

Run the PocketCoffea config for the trigger SF measurement:

```bash
pocket-coffea run --cfg config_trigger_sf_FH.py ...
```

### 2. Compute trigger efficiencies and scale factors, inside your output folder

```bash
python scripts/trigger_sf/trigger_efficiency.py --cfg parameters_dump.yaml -i output_all.coffea -o plots_sf -op scripts/trigger_sf/plotting_style_triggersfs.yaml --overwrite --save_plots
```

### 3. Combine SF JSONs

```bash
python scripts/trigger_sf/combine_sf_json.py -i plots_sf/correction_maps/ -o sf_trigger_FH_combined_2024.json --year 2024 --plotting_style scripts/trigger_sf/plotting_style_triggersfs.yaml
```

The `--plotting_style` argument must point to the yaml file containing the `correlation` block (per-category α values used for the trigger-leg correlation systematic).

The output `sf_trigger_FH_combined_2024.json` contains the combined correction map ready for use in the analysis, with an `n_bjets` axis covering **1, 2, 3, 4** (`4` meaning ≥4 b-jets). The **inclusive category is not included** in this combined file.

It contains the following corrections:
- `sf_trigger_FH` — nominal SF
- `sf_trigger_FH_statUp` / `sf_trigger_FH_statDown` — statistical uncertainty
- `sf_trigger_FH_eraUp` / `sf_trigger_FH_eraDown` — data-taking era uncertainty
- `sf_trigger_FH_JESUp` / `sf_trigger_FH_JESDown` — AK4 jet energy scale uncertainty
- `sf_trigger_FH_JERUp` / `sf_trigger_FH_JERDown` — AK4 jet energy resolution uncertainty
- `sf_trigger_FH_totalUp` / `sf_trigger_FH_totalDown` — combined total uncertainty (stat ⊕ era ⊕ correlation ⊕ JES ⊕ JER, added in quadrature); **use this for analysis**, the individual variations above are kept only for transparency/cross-checks

**Note:** AK8 JES/JER variations are intentionally excluded — the FH selection only uses AK4 jets, so AK8 variations have zero effect on the SF.


