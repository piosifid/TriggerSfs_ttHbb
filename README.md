# Trigger Scale Factors — ttHbb

Code and configs for computing trigger scale factors (SFs) for the ttH(bb) analysis, across three decay channels.

## Channels

- **[`dilepton/`](dilepton/)** — dileptonic channel, cut-based lepton selection. The whole directory is the trigger-SF codebase (e.g. `make_trigger_sf.py`, `trigger_efficiency.py`, `plot_efficiency.py`). Methodology based on AN-2019-008.
- **[`hadronic/`](hadronic/)** — fully hadronic channel. Built inside the full `ttHbb-fully-hadronic` analysis framework; the trigger-SF-specific entry points are `config_trigger_sf_FH.py`, `config_correlation.py`, `params/triggers_forSFs.yaml`, and `scripts/trigger_sf/`.
- **[`semilepton/configs/ttHbb-Run3/semileptonic/triggerSF/`](semilepton/configs/ttHbb-Run3/semileptonic/triggerSF/)** — semileptonic channel. Built inside the full `pocketcoffea-tth-configs` framework; the trigger-SF work is self-contained in this one folder. This folder actually holds **two** trigger-SF measurements side by side: the semileptonic (single-lepton) one, and a second copy of the dileptonic pipeline built on promptMVA (BDT-based) lepton selection instead of the cut-based selection used in `dilepton/` — that promptMVA copy lives here because it's needed for the promptMVA analysis variant.

Both the semileptonic and dileptonic (promptMVA or not) methodologies are based on AN-2019-008.

Note: the top-level `README.md` inside `hadronic/` and `semilepton/` documents the general analysis framework each was built from, not the trigger-SF extraction work itself.

## Trigger-SF documentation

Each channel above will get its own README specifically documenting the trigger-SF extraction (what each script does, how to run it, inputs/outputs) — these are being written one channel at a time.
