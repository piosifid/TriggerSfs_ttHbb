# Trigger Scale Factors — Fully Hadronic

Location: `scripts/trigger_sf/` (config files themselves live at the repo root: `config_trigger_sf_FH.py`, `config_correlation.py`).

Tag-and-probe measurement of the fully-hadronic (FH) trigger efficiency: SingleMuon is the tag
(reference) trigger, the combined HT/b-tag-seeded triggers (`JetMET0`, `JetMET1`, `ParkingHH` —
year-dependent, see below) are the probe. The main SF is a 2D map in HT vs. 6th-jet-$p_T$,
routed by number of b-tagged jets (1/2/3/4, with 4 meaning ≥4) in the final combined
correctionlib file. Built on [PocketCoffea](https://github.com/PocketCoffea/PocketCoffea).

All commands should be run from the **repo root** (`hadronic/`).

**Note on the trigger names:** `params/triggers_forSFs.yaml` shows the probe trigger set changes
composition across years — 2022/2023 use a long list of `PFHT...` paths under a `JetMET`
(2022) or `JetMET0`/`JetMET1`/`ParkingHH` (2023) label; 2024 uses a much shorter, PNet-based list.
The configs below hardcode `primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"]`, which only
exists as a set for 2023/2024 — running this for 2022 would need updating those dataset names
(2022 only has a single `JetMET` primary dataset in the yaml).

## Object/event selection

- `tthbb_fh/workflows/workflow.py` (`ttHbbFullyHadronicProcessor`) — standard FH object cleaning
  (`ElectronGood` via `electron_veto_selection`, `MuonGood`, `JetGood`, `BJetGood`). Note this is the
  *general* FH processor, also used by the main (lepton-vetoed) FH analysis — for trigger SF
  purposes the interesting selection is the preselection `Cut`, not this class.
- `tthbb_fh/lib/cuts/custom_cuts.py` — `fullyhadronic_triggerSF_presel` / `_presel_7jet`: both wrap
  `custom_cut_functions.fullyhadronic_triggerSF`, which requires exactly 1 tight muon (the tag
  lepton — this is *not* the lepton-vetoed main-analysis selection), ≥6 jets (or ≥7 for the `_7jet`
  variant), ≥1 b-jet, HT > 500 GeV, and 6th-jet $p_T$ > 40 GeV. The 1-muon requirement is what makes
  the sample selectable independently of the FH triggers (SingleMuon fires on the muon, not on the
  jet/HT activity), giving an unbiased probe sample.
- `had_lhe` and `get_ttB_id` are imported into both trigger-SF configs but `had_lhe` isn't actually
  referenced in either config's skim/preselections/categories — looks unused for this measurement.
- `params/triggers_forSFs.yaml` — the year-by-year HLT path lists referenced by `get_HLTsel(...)`
  above; this is what actually resolves `"SingleMuon"` / `"JetMET0"` / etc. to real trigger names.

## Pipeline (run in this order)

### 1. Correlation systematic

`config_correlation.py` measures how correlated the SingleMuon tag trigger is with the combined FH
probe trigger — six categories: `FH_pass_SM_Trigger`/`fail`, `FH_pass_HLT_Trigger`/`fail`,
`FH_pass_Both_Trigger`/`fail`, with **no HLT requirement in the skim** (unbiased on both legs) so
the fraction of tag-firing events that also have the probe fire (and vice versa) can be measured
directly.

**As currently checked into the repo, this config looks mid-edit and not ready to run as-is:** the
sample filter has `"Vjets"` and `"VV"` (background MC) active, with `DATA_Muon`, `TTToLNu2Q`, and
the other ttbar/signal samples all commented out. A correlation measurement over background-only
MC isn't what you'd want for a real measurement — you'd need `DATA_Muon` (or at least the ttbar
samples) uncommented before running this for real.

**Where the result goes — and a gap:** the correlation fraction is meant to land in the
`correlation` block of a `plotting_style.yaml`, read by `combine_sf_json.py` (step 4) via its
`--plotting_style` argument. Right now, **`scripts/trigger_sf/plotting_style_triggersfs.yaml` has
no `correlation` block at all** (checked directly — not even a placeholder like the `1.0` stand-in
values in the semileptonic channel). `combine_sf_json.py`'s `load_correlation_fractions()` handles
this gracefully — it prints a `[WARNING] No correlation entry for ...` per category and defaults to
`0.0` — but that means every combined SF produced so far has had **zero** correlation contribution
to its total uncertainty. Running step 1 for real and adding a `correlation:` block (per year, per
`FH_1b_pass`/`FH_2b_pass`/`FH_3b_pass`/`FH_4b_pass`) to that yaml is outstanding.

### 2. Histogram production

`config_trigger_sf_FH.py` — tag = SingleMuon fires (also required in the skim), probe = combined
`JetMET0`/`JetMET1`/`ParkingHH` pass/fail. Categories:

| Category | Preselection | Split by |
|---|---|---|
| `FH_pass` / `FH_fail` | `fullyhadronic_triggerSF_presel` (≥6 jets) | — (inclusive over b-jets) |
| `FH_7jet_pass` / `FH_7jet_fail` | `fullyhadronic_triggerSF_presel_7jet` (≥7 jets) | — |
| `FH_1b_pass` / `FH_1b_fail` | ≥6 jets | exactly 1 b-jet |
| `FH_2b_pass` / `FH_2b_fail` | ≥6 jets | exactly 2 b-jets |
| `FH_3b_pass` / `FH_3b_fail` | ≥6 jets | exactly 3 b-jets |
| `FH_4b_pass` / `FH_4b_fail` | ≥6 jets | ≥4 b-jets |
| `inclusive` | `passthrough` | — |

The `FH_{1,2,3,4}b_pass` categories are the ones step 4 actually combines; `FH_pass`/`FH_7jet_pass`
look like cross-checks (e.g. to see whether the 6- vs 7-jet requirement changes the plateau) rather
than inputs to the final SF.

The main 2D histogram is `j6pt_vs_HT` (HT × 6th-jet $p_T$, both variable-binned). Critically, this
config also declares a **shape variation**: `variations.shape.common.inclusive: ["jet_calibration"]`
— i.e. the AK4 jet energy scale/resolution (JES/JER) systematics are propagated as full reprocessed
shape variations of every histogram, not as a separate config or category. This is what step 3's
JES/JER output comes from "for free."

### 3. Efficiency & SF computation — one run covers everything

`trigger_efficiency.py` uses `plot_efficiency_separate4Fs.py`. Unlike the dileptonic/semileptonic
channels, **both** `plot_efficiency_maps_spliteras` and `plot_efficiency_maps` are active together
in the function list at the bottom of the file (the MET/njets/NPV split functions are imported but
commented out — not applicable here, FH's systematics are era and JES/JER, not MET/njets/NPV
envelopes):

    for function in [
        plot_efficiency_maps_spliteras,
        plot_efficiency_maps,
    ]:

Because both functions run in the same process over the same `shapes_to_plot`, their per-category
results are merged directly in memory (`update_recursive`) — there's no copy-`.npy`-between-runs
step like the dileptonic channel needs for its era/envelope components. And because JES/JER are
declared as a *shape* variation in step 2's config (not a separate run), `PlotManager` hands
`plot_efficiency_maps` one `shape` object per systematic variation automatically — so the JES/JER
`Up`/`Down` ratios show up as extra variation keys (`AK4PFPuppi_JES_TotalUp`/`Down`,
`AK4PFPuppi_JERUp`/`Down`) in the same output, with **no extra step needed**. In practice: **one
run of `trigger_efficiency.py` over the full `output_all.coffea` from step 2 produces every
category's per-category correctionlib JSON** (`correction_maps/sf_trigger_j6pt_vs_HT_{year}_{cat}.json`,
via `save_corrections()`), with all of nominal/stat/era/JES/JER already inside each one.

**Two files in this folder aren't actually used by this script:** `sf_json_export.py` and
`systematics.py` are present (and are near-identical to the copies in `dilepton/` and
`semilepton/.../triggerSF/`) but `trigger_efficiency.py` never imports either of them — FH doesn't
build the "rich" per-category JSON the other channels do; it goes straight from `save_corrections()`
to `combine_sf_json.py` in step 4. These two files look like leftovers from copying the pipeline
scaffolding across channels rather than something still in use here.

### 4. Combine into the final correctionlib JSON

`combine_sf_json.py` reads the four `FH_{1,2,3,4}b_pass` per-category JSONs from step 3's
`correction_maps/` and combines them into one file with an `n_bjets` integer axis (1/2/3/4, 4
meaning ≥4) on top of the HT × 6th-jet-$p_T$ binning. **The inclusive `FH_pass` category is
deliberately excluded** — the combined file only covers the b-jet-split categories. Output
corrections:

- `sf_trigger_FH` — nominal SF
- `sf_trigger_FH_statUp`/`statDown` — statistical uncertainty
- `sf_trigger_FH_eraUp`/`eraDown` — data-taking era uncertainty
- `sf_trigger_FH_JESUp`/`JESDown` — AK4 JES (`JES_Total`) uncertainty
- `sf_trigger_FH_JERUp`/`JERDown` — AK4 JER uncertainty
- `sf_trigger_FH_totalUp`/`totalDown` — `nominal ± sqrt(stat² + era² + corr² + JES² + JER²)`,
  each term computed as `|Up_variation − nominal|` (i.e. the *Up* variation's distance from nominal
  is reused as a symmetric estimate for both the Up and Down total) — **use this one for analysis**,
  the individual variations above are kept for transparency/cross-checks only

AK8 JES/JER variations are intentionally excluded from `sf_trigger_FH_total*` — the FH selection
only uses AK4 jets, so AK8 variations have zero effect on this SF. The correlation term in
`total*` currently evaluates to `0.0` for every category, per the gap described in step 1.

## Other files

- `combine_sf_json.py` — see step 4; well-commented, includes a full docstring at the top of the file.
- `lumi.py`, `systematics.py` — byte-for-byte identical to the copies in `dilepton/` and
  `semilepton/.../triggerSF/` (diffed to confirm); `systematics.py` isn't imported by anything in
  this folder (see step 3 note above), `lumi.py`'s per-era luminosities feed the `spliteras`
  computation inside `plot_efficiency_separate4Fs.py`.
- `sf_json_export.py` — present but unused, see step 3.
- `plotting_style_triggersfs.yaml` — the config consumed by both `trigger_efficiency.py`
  (`--cfg`/`-op`) and `combine_sf_json.py` (`--plotting_style`); currently missing the `correlation`
  block (step 1).
- `plot_efficiency_separate4Fs.py` — same `EfficiencyMap`-style engine as the other channels'
  `plot_efficiency*.py` files, adapted for FH's era/JES/JER systematics instead of MET/njets/NPV
  envelopes.

Separately, at the repo root: `datasets/trigger_sf/` (dataset JSONs used by both configs above),
`params/triggers_forSFs.yaml` (HLT paths, see above), `params/btagging.yaml`, `params/variations.yaml`
(declares which shape variations, incl. `jet_calibration`, are available to opt into),
`params/run_options.yaml` / `params/executor_options.yaml` (Dask/HTCondor executor settings for
lxplus, used below).

## How to run — command reference

The executor flags below (`-e dask@lxplus --process-separately -ro params/run_options.yaml`) are
the **real, confirmed commands** — copied from `scripts/tasks/compute_trigger_efficiency.sh`, which
runs the equivalent step for the main FH analysis on lxplus/HTCondor via Dask (a different executor
setup than the dileptonic/semileptonic channels, which use `dask@swan`). One discrepancy worth
flagging: that script references `--cfg config_triggers.py`, but no file by that name exists
anywhere in this repo snapshot — `config_trigger_sf_FH.py` is what's actually here and matches the
categories/pipeline described above, so it's used below instead. Worth confirming with whoever
wrote `compute_trigger_efficiency.sh` whether `config_triggers.py` was an older name for the same
config, a different config entirely, or simply not yet added to this repo.

### Step 1 — Correlation (needs the sample-filter fix from step 1 above before it's meaningful)

```bash
pocket-coffea run --cfg config_correlation.py -e dask@lxplus --process-separately \
    -o out_corr_2024 -ro params/run_options.yaml
```

Then extract the correlation fraction per `FH_{1,2,3,4}b_pass` category from `out_corr_2024/output_all.coffea`
and add a `correlation:` block to `scripts/trigger_sf/plotting_style_triggersfs.yaml` (no existing
notebook/script for this step was found in the repo, unlike the dileptonic channel's
`Correlation_Calc.ipynb` — this extraction step needs to be written or located).

### Step 2 — Histogram production

```bash
pocket-coffea run --cfg config_trigger_sf_FH.py -e dask@lxplus --process-separately \
    -o out_trigger_2024 -ro params/run_options.yaml
```

Writes `out_trigger_2024/output_all.coffea` and `out_trigger_2024/parameters_dump.yaml`, covering
every category in the table above in one run.

### Step 3 — Efficiency & SF computation (one run, all categories and variations at once)

```bash
python scripts/trigger_sf/trigger_efficiency.py \
    --cfg out_trigger_2024/parameters_dump.yaml \
    -op scripts/trigger_sf/plotting_style_triggersfs.yaml \
    -i out_trigger_2024/output_all.coffea \
    -o plots_sf --overwrite --save_plots
```

This matches the command already in this file before my edits (`--cfg parameters_dump.yaml -op
plotting_style_triggersfs.yaml`), now with the concrete input/output directory names from step 2.
Writes one JSON per category to `plots_sf/correction_maps/sf_trigger_j6pt_vs_HT_2024_<cat>.json`.

### Step 4 — Combine into the final correctionlib JSON

```bash
python scripts/trigger_sf/combine_sf_json.py \
    -i plots_sf/correction_maps/ \
    -o sf_trigger_FH_combined_2024.json \
    --year 2024 \
    --plotting_style scripts/trigger_sf/plotting_style_triggersfs.yaml
```

Produces `sf_trigger_FH_combined_2024.json` — the `n_bjets`-routed correctionlib file described in
step 4 above, ready to be evaluated as `evaluate(n_bjets, JetGood_Ht, jet6_pt)` per correction name
in the main FH analysis. (Where/how this gets applied downstream — the FH equivalent of
`dilepton/custom_weights_DL.py` — wasn't located in this pass; worth pointing me at that file next
if you want it cross-checked the way `custom_weights_DL.py` was for the dileptonic channel.)
