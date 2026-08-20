# Semileptonic Channel — Trigger Scale Factors

Location: `configs/ttHbb-Run3/semileptonic/triggerSF/`

This folder actually contains **two separate trigger-SF measurements** that happen to live
side by side:

1. **Semileptonic (single-lepton) trigger SF** — the main content of this folder. Tag-and-probe
   measurement of the electron-leg and muon-leg trigger efficiencies separately, using
   promptMVA-based lepton selection. This is the "real" semileptonic-channel measurement.
2. **Dileptonic trigger SF, promptMVA variant** — a second, parallel copy of the ee/eμ/μμ
   dileptonic trigger-SF pipeline documented in `dilepton/README.md` at the top of this repo,
   but built on promptMVA (BDT-based) lepton IDs instead of the cut-based IDs used in the
   top-level `dilepton/` folder. Confirmed this is intentional and both pipelines are maintained
   — this one specifically serves the promptMVA analysis variant.

Both use [PocketCoffea](https://github.com/PocketCoffea/PocketCoffea) and the same tag-and-probe
methodology as the other channels.

**Important — filename collision:** `Uncertainty_cfg_DE.py`, `Uncertainty_cfg_DM.py`, and
`Uncertainty_cfg_EM.py` exist in *both* the top-level `dilepton/` folder and here, with the same
names but different contents (this folder's copies import `workflow_dileptonic` / the promptMVA
object selection; the `dilepton/` copies import the cut-based `workflow`/`Base_processor`). Always
run from inside the directory whose pipeline you mean to use — don't mix the two up.

## Shared object selection

- `workflow_semileptonic.py` / `workflow_dileptonic.py` — both define the same processor class,
  `ttHbb_btagSF_promptMVA(BaseProcessorABC)`. Electron/muon selection goes through
  `lepton_selection_promptMVA` (a BDT working point), and for 2022/2023 an `ElectronMVAEvaluator`/
  `MuonMVAEvaluator` is run inline to compute the promptMVA score before applying the ID cut — this
  is the key difference from the cut-based `apply_object_preselection` in `dilepton/Base_processor.py`
  and `hadronic`. `workflow_dileptonic.py` additionally builds the dilepton pair (`get_dilepton`) and
  adds `etaSC` to `ElectronGood`.
- `custom_cuts.py` / `custom_cut_functions.py` — preselection `Cut` objects and their mask functions:
  - `semileptonic_presel` — baseline single-lepton selection (exactly 1 lepton, njet≥4, nbjet≥2, MET>20).
  - `triggerSF_singlelepton_presel` — the tag-and-probe preselection: exactly 1 tight muon **and**
    1 tight electron, ≥4 jets, no extra leptons (`nLeptonVeto == 0`). This is what makes the sample
    unbiased for measuring either trigger leg against the other lepton flavor's trigger as tag.
  - `dileptonic_presel` / `triggerSF_dilepton_presel` — both wrap the same `dileptonic()` cut function
    used for the promptMVA DL pipeline; `triggerSF_dilepton_presel` doesn't appear to be referenced by
    any config read so far — possibly unused, not confirmed.
  - `custom_weights.py` here only defines `SF_top_pt` — the trigger-SF weight itself is applied
    downstream in the main semileptonic/dileptonic analysis code, not in this folder.

## Pipeline A — Semileptonic (single-lepton) trigger SF

### 1. Correlation systematic

`config_triggerSF_correlation.py` measures the correlation between the two single-lepton triggers
(SingleMuon, SingleEle) that feeds the `corr` uncertainty component. Unlike the dileptonic
correlation measurement, this one applies **no HLT requirement in the skim** and only runs over
ttbar MC (comment in the file: *"MC only, need unbiased denominator"*) — categories `den` (no
trigger requirement), `SingleMuon_fires`, `SingleEle_fires`, `both_fire`.

**Not yet run for this channel:** `plotting_style_triggersfs_SL.yaml`'s `correlation` block currently
has every year/category hardcoded to `1.0` with the comment `# update after correlation run` — since
`corr_frac = |1 - value|`, a value of `1.0` means the correlation uncertainty is currently **zero**
for every semileptonic trigger SF produced so far. Running this config and filling in the real
fraction (same manual step as the dileptonic channel — see step 4 below) is still outstanding.

### 2. Histogram production

Two configs, each a tag-and-probe measurement of one lepton flavor's trigger, using the *other*
flavor's single-lepton trigger as an unbiased tag:

| Config | Tag (must fire) | Probe (pass/fail) | 2D SF binning |
|---|---|---|---|
| `config_triggerSF_singleEle.py` | SingleMuon | SingleEle | electron pT × supercluster eta |
| `config_triggerSF_singleMu.py` | SingleEle | SingleMuon | muon pT × eta (signed and \|eta\|) |

Both use `triggerSF_singlelepton_presel` and produce categories `SingleEle_pass`/`SingleEle_fail`
(electron config) or `SingleMu_pass`/`SingleMu_fail` (muon config).

### 3. Efficiency & SF computation

`trigger_efficiency.py` (no suffix — this is the semileptonic one) uses `plot_efficiency_SL.py`.
By default, only `plot_efficiency_maps` (nominal + stat) is active in the function list at the
bottom of the file — the split-systematic functions (`plot_efficiency_maps_splitMET/splitNJets/
splitNPV/spliteras/splitHT`) are imported but not wired into the loop, same situation as the
original dileptonic pipeline in `dilepton/trigger_efficiency.py`. Getting the full uncertainty
breakdown for this channel would need the same uncomment → run → copy-`.npy` → rerun sequence
documented in the dileptonic README — this hasn't been exercised for the semileptonic channel yet.

**Two outputs are produced per run**, and they're not the same thing:

- A "rich" per-category JSON via `sf_json_export.py` (`{histname}__complete.json`) — the
  `_should_emit_json()` allow-list in `plot_efficiency_SL.py` includes `SingleEle_pass` and
  `SingleMu_pass` (it's actually a shared list covering DL, FH, and SL category names all at once —
  this file looks like it's copy-pasted across channels).
- A directly-exported correctionlib JSON **per category**, via the `save_corrections()` function
  at the bottom of `trigger_efficiency.py`: it stacks whatever variations came out of the function
  list onto a `variation` `StrCategory` axis and converts straight to correctionlib
  (`correctionlib.convert.from_histogram`), writing `sf_trigger_{map_name}_{cat}.json` into
  `correction_maps/`.

Unlike the dileptonic case, there's **no combination step** analogous to `make_trigger_sf.py` for
the single-lepton legs — since the electron and muon triggers are independent objects (no
`lep_flav` routing needed), the direct per-category file from `save_corrections()` for
`SingleEle_pass` and the one for `SingleMu_pass` each appear to already be the final,
application-ready correctionlib file for that lepton flavor. What (if anything) consumes the
"rich" JSON for these two categories is not confirmed.

## Pipeline B — Dileptonic trigger SF (promptMVA variant)

### 1. Correlation systematic

No dedicated correlation config was found for this pipeline in this folder. The `correlation`
block in `plotting_style_triggersfs_DL.yaml` here has the **same numeric values**
(`DoubleEle_pass: 0.99092`, `DoubleMu_pass: 0.99868`, `EleMu_pass: 0.99027`, identical across every
year) as `dilepton/params/plotting_style.yaml`. That strongly suggests this promptMVA yaml's
correlation block was copied over from the cut-based dileptonic measurement rather than
independently remeasured with promptMVA lepton IDs — worth confirming whether that's intentional
(same physical effect regardless of lepton ID) or a placeholder that still needs its own run.

### 2. Histogram production

`Uncertainty_cfg_DE.py` / `Uncertainty_cfg_DM.py` / `Uncertainty_cfg_EM.py` (this folder's promptMVA
copies — see the filename-collision warning above), same category structure as the cut-based
version: `DoubleEle_pass`/`DoubleMu_pass`/`EleMu_pass` pass/fail against the MET reference trigger.

### 3. Efficiency & SF computation — single pass, and a likely ordering issue

`trigger_efficiency_DL.py` uses `plot_efficiency_DL.py` and, unlike the cut-based dileptonic
pipeline, runs **all five** functions in one invocation instead of three separate runs:

    for function in [
        plot_efficiency_maps,
        plot_efficiency_maps_splitMET,
        plot_efficiency_maps_splitNJets,
        plot_efficiency_maps_splitNPV,
        plot_efficiency_maps_spliteras,
    ]:

That's a nice simplification in principle, but as currently *ordered* it looks like it doesn't
actually work as intended: the outer loop runs one function across all histograms before moving to
the next (`plot_efficiency_maps` first, `spliteras` last). `plot_efficiency_maps` builds and
**saves** the rich JSON immediately — including trying to load `{histname}__era__{cat}.npy` /
`__env_met__`/`__env_njets__`/`__env_npv__` `.npy` files. But those `.npy` files are only written
by the split/era functions, which run *after* `plot_efficiency_maps` in this list — so on a clean
output directory, they won't exist yet when `plot_efficiency_maps` runs, and the era/envelope
components would be silently written as absent (falling back to only stat+corr in `total_abs`) even
though the same run goes on to compute them a moment later. If you want the full uncertainty
breakdown out of a single invocation, the split/era functions would need to run **before**
`plot_efficiency_maps` in that list (or run it twice — splits first, then nominal — same idea as
the 3-pass approach in the cut-based dileptonic pipeline). Not fixed here since it touches your
analysis logic directly — flagging it in case it explains any missing envelope/era components you
might have noticed in this pipeline's output.

This script also patches `pocket_coffea.parameters.lumi.lumi` with the `"2024"` entry from this
folder's local `lumi.py` at import time, since upstream PocketCoffea doesn't ship 2024 lumi values
for this era-splitting to work off of.

### 4. Final combination

`make_trigger_sf_DL.py` — same design as `dilepton/make_trigger_sf.py`: combines the three
flavor-category rich JSONs into one correctionlib correction with inputs
`(lep_flav, pt_leading, pt_trailing, variation)`.

## Other files (identical to `dilepton/`)

- `lumi.py`, `systematics.py`, `sf_json_export.py` — byte-for-byte identical to the copies in the
  top-level `dilepton/` folder (diffed to confirm).
- `params/` — `HLT_triggers_SL.yaml`, `HLT_triggers_DL.yaml`, `object_preselection_semilep.yaml`,
  `object_preselection_dilep.yaml`, `executor_options.yaml`.
- `plotting_style_triggersfs_SL.yaml` / `plotting_style_triggersfs_DL.yaml` — config consumed by
  `trigger_efficiency.py` / `trigger_efficiency_DL.py` respectively; each carries its pipeline's
  `correlation` block (see above) and `parameters_eff`/`opts_eff` plotting settings.
- `datasets_semilep/`, `datasets_dilep/` — dataset JSON definitions for each pipeline.
- `plot_efficiency_SL.py` / `plot_efficiency_DL.py` — same `EfficiencyMap`-based engine documented
  in the dileptonic README; `plot_efficiency_SL.py`'s category allow-list also includes fully-hadronic
  category names (`FH_1b_pass` etc.), suggesting it may be a shared/copy-pasted file across channels
  rather than SL-specific.

## How to run — command reference

Executor flags (`-e dask@swan -ro params/executor_options.yaml`) are confirmed for the
`pocket_coffea run` steps — same SWAN Dask cluster as the top-level `dilepton/` channel. The
`--cfg parameters_dump.yaml -op <plotting-style yaml>` pattern for the efficiency scripts is also
confirmed — cross-checked against the real working commands in `hadronic/scripts/trigger_sf/README.md`
and the Run 2 predecessor at `semilepton/configs/ttHbb-Run2/semileptonic/semileptonic_triggerSF/README.md`.
Every `pocket_coffea run` writes a `parameters_dump.yaml` (the fully-resolved run parameters) into
its own output directory — that's what `--cfg` must point to for the efficiency step, with `-op`
layering the plotting-style yaml (correlation values, binning options) on top. Still a guess:
`<histname>` — the exact histogram/variable name used for the 2D SF maps in each pipeline.

### Pipeline A — Semileptonic

```bash
# Step 1 — correlation (still outstanding — values in the yaml are placeholders)
pocket_coffea run --cfg config_triggerSF_correlation.py -o out_corr_sl_2024 -e dask@swan -ro params/executor_options.yaml
# then manually fill plotting_style_triggersfs_SL.yaml's correlation.2024.{SingleEle_pass,SingleMu_pass}

# Step 2 — histogram production, one run per lepton flavor
pocket_coffea run --cfg config_triggerSF_singleEle.py -o out_ele_hist -e dask@swan -ro params/executor_options.yaml
pocket_coffea run --cfg config_triggerSF_singleMu.py  -o out_mu_hist  -e dask@swan -ro params/executor_options.yaml

# Step 3 — efficiency & SF computation (nominal + stat only, by default)
python trigger_efficiency.py --cfg out_ele_hist/parameters_dump.yaml -op plotting_style_triggersfs_SL.yaml \
    -i out_ele_hist/output_all.coffea -o out_ele_final --save_plots
python trigger_efficiency.py --cfg out_mu_hist/parameters_dump.yaml -op plotting_style_triggersfs_SL.yaml \
    -i out_mu_hist/output_all.coffea  -o out_mu_final  --save_plots
# -> out_ele_final/correction_maps/sf_trigger_electron_pt_etaSC_*__SingleEle_pass.json
# -> out_mu_final/correction_maps/sf_trigger_muon_pt_eta_*__SingleMu_pass.json
# these per-category files are the final, application-ready electron-leg / muon-leg trigger SFs.
```

### Pipeline B — Dileptonic (promptMVA)

```bash
# Step 1 — histogram production, one run per flavor (run from inside this triggerSF/ directory,
# not from dilepton/, so the promptMVA versions of these same-named files are picked up)
pocket_coffea run --cfg Uncertainty_cfg_DE.py -o out_ee_hist   -e dask@swan -ro params/executor_options.yaml
pocket_coffea run --cfg Uncertainty_cfg_DM.py -o out_mumu_hist -e dask@swan -ro params/executor_options.yaml
pocket_coffea run --cfg Uncertainty_cfg_EM.py -o out_emu_hist  -e dask@swan -ro params/executor_options.yaml

# Step 2 — efficiency & SF computation, one run per flavor
# (single pass — see the ordering caveat above; confirm envelope/era components actually land
# in the output before relying on them)
python trigger_efficiency_DL.py --cfg out_ee_hist/parameters_dump.yaml -op plotting_style_triggersfs_DL.yaml \
    -i out_ee_hist/output_all.coffea   -o out_ee_final   --save_plots
python trigger_efficiency_DL.py --cfg out_mumu_hist/parameters_dump.yaml -op plotting_style_triggersfs_DL.yaml \
    -i out_mumu_hist/output_all.coffea -o out_mumu_final --save_plots
python trigger_efficiency_DL.py --cfg out_emu_hist/parameters_dump.yaml -op plotting_style_triggersfs_DL.yaml \
    -i out_emu_hist/output_all.coffea  -o out_emu_final  --save_plots

# Step 3 — combine into the final correctionlib JSON
python make_trigger_sf_DL.py \
    out_ee_final/trigger_efficiency/<histname>__complete.json \
    out_emu_final/trigger_efficiency/<histname>__complete.json \
    out_mumu_final/trigger_efficiency/<histname>__complete.json \
    -o sf_trigger_DL_promptMVA_2024.json \
    --name sf_trigger_DL_promptMVA_2024 \
    --hist-label <histname>_2024
```
