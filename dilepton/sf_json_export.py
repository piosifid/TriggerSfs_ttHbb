# sf_json_export.py
import os, json
from typing import Dict, Any
import numpy as np
from collections.abc import Mapping

def _asarr(x):
    return np.asarray(x, dtype=float)

def _aslist(x):
    # For uncertainty magnitudes ("abs") and bin edges: missing/undefined -> 0.
    a = _asarr(x)
    a = np.nan_to_num(a, nan=0.0, posinf=0.0, neginf=0.0)
    return a.tolist()

def _aslist_sf(x):
    # For scale-factor-valued fields ("sf"): a bin with no MC/data statistics produces
    # NaN (0/0) upstream, which used to be written out as a literal SF of 0.0 here --
    # multiplying an event weight by that would zero it out entirely. 1.0 (no correction)
    # is the correct neutral placeholder for a missing scale factor.
    a = _asarr(x)
    a = np.nan_to_num(a, nan=1.0, posinf=1.0, neginf=1.0)
    return a.tolist()

def _load_maybe(path, fallback=0.0):
    return _asarr(np.load(path)) if os.path.exists(path) else _asarr(fallback)

def build_complete_json_block_2d(emap, cat, *, energy_str="13.6 TeV") -> Dict[str, Any]:
    """
    Build the complete JSON block for ONE (histname, category) in 2D,
    consolidating anything produced earlier (era/env .npy). Safe if files are missing.
    """
    assert emap.dim == 2, "This builder is for 2D maps."

    axx, axy = emap.axis_x, emap.axis_y

    # Nominal SF & stat straight from the current EfficiencyMap (nominal run)
    sf_nom = _asarr(emap.eff[{'map': 'sf'}].values())
    stat_abs = _asarr(emap.unc_eff[{'map': 'unc_sf'}].values())
    shape = sf_nom.shape

    def load_npy_if_valid(path):
        if os.path.exists(path):
            arr = _asarr(np.load(path))
            if arr.shape == shape:
                return arr
        return None

    # Paths
    era_path = os.path.join(emap.plot_dir, f"{emap.histname}__era__{cat}.npy")
    env_met_path   = os.path.join(emap.plot_dir, f"{emap.histname}__env_met__{cat}.npy")
    env_njets_path = os.path.join(emap.plot_dir, f"{emap.histname}__env_njets__{cat}.npy")
    env_npv_path   = os.path.join(emap.plot_dir, f"{emap.histname}__env_npv__{cat}.npy")

    era_abs    = load_npy_if_valid(era_path)
    env_met    = load_npy_if_valid(env_met_path)
    env_njets  = load_npy_if_valid(env_njets_path)
    env_npv    = load_npy_if_valid(env_npv_path)
    corr_frac = 0.0
    try:
        cfg = emap.config.get('correlation', {})
        year_corr_dict = cfg.get(str(emap.year), cfg.get(emap.year, None))


        if isinstance(year_corr_dict, Mapping):
            normalized_keys = {k.strip().lower(): v for k, v in year_corr_dict.items()}
            cat_key = cat.strip().lower()

            if cat_key in normalized_keys:
                v = normalized_keys[cat_key]
                corr_frac = abs(1.0 - float(v))
            else:
                import warnings
                warnings.warn(f"Category '{cat}' not found in correlation config for year '{emap.year}'")
        elif isinstance(year_corr_dict, float):
            corr_frac = abs(1.0 - float(year_corr_dict))
        else:
            corr_frac = 0.0
    except Exception as e:
        import warnings
        warnings.warn(f"Failed to extract correlation for {emap.year}/{cat}: {e}")

    corr_abs = np.full_like(sf_nom, corr_frac, dtype=float)



    # Variations
    def pm(base, delta):
        return base - delta, base + delta

    statDown, statUp = pm(sf_nom, stat_abs)
    corrDown, corrUp = pm(sf_nom, corr_abs)

    eraDown = eraUp = None
    if era_abs is not None:
        eraDown, eraUp = pm(sf_nom, era_abs)

    metDown = metUp = njetsDown = njetsUp = npvDown = npvUp = None
    all_env_exist = all(x is not None for x in [env_met, env_njets, env_npv])
    if all_env_exist:
        metDown,   metUp   = pm(sf_nom, env_met)
        njetsDown, njetsUp = pm(sf_nom, env_njets)
        npvDown,   npvUp   = pm(sf_nom, env_npv)
        env_abs = np.maximum.reduce([env_met, env_njets, env_npv])
    else:
        env_abs = None

    # Total = sqrt(stat^2 + era^2 + max_env^2 + corr^2)
    uncert_sources = [stat_abs, corr_abs]
    if era_abs is not None:
        uncert_sources.append(era_abs)
    if env_abs is not None:
        uncert_sources.append(env_abs)
    total_abs = np.sqrt(np.sum([u**2 for u in uncert_sources], axis=0))
    totalDown, totalUp = pm(sf_nom, total_abs)

    # Lumi fractions meta (present only if spliteras was run)
    lumi_fracs = {}
    if getattr(emap, "mode", "") == "spliteras":
        lumi_fracs = {k: float(v) for k, v in getattr(emap, "lumi_fractions", {}).items()}

    return {
        "version": 1,
        "histname": emap.histname,
        "category": cat,
        "year": str(emap.year),
        "mode": emap.mode,
        "axes": {
            "x": {"name": axx.name, "label": axx.label, "edges": _aslist(axx.edges)},
            "y": {"name": axy.name, "label": axy.label, "edges": _aslist(axy.edges)},
        },
        "meta": {
            "lumi_fractions": lumi_fracs,
            "energy": energy_str,
            "units": "dimensionless SF",
            "provenance": {
                "stat_source": "unc_sf",
                "era_method": "lumi-weighted diff (Σ w_i * SF_i) - SF_tot",
                "envelopes": ["met", "njets", "npv"],
                "corr_fraction": float(corr_frac),
                "loaded_files": {
                    "era": os.path.basename(era_path) if era_abs is not None else None,
                    "env_met": os.path.basename(env_met_path) if env_met is not None else None,
                    "env_njets": os.path.basename(env_njets_path) if env_njets is not None else None,
                    "env_npv": os.path.basename(env_npv_path) if env_npv is not None else None,
                }
            },
        },
        "maps": {
            "nominal": { "sf": _aslist_sf(sf_nom) },
            "components": {
                "stat":      { "abs": _aslist(stat_abs) },
                **({"era": { "abs": _aslist(era_abs) }} if era_abs is not None else {}),
                **({"met_env": { "abs": _aslist(env_met) }} if env_met is not None else {}),
                **({"njets_env": { "abs": _aslist(env_njets) }} if env_njets is not None else {}),
                **({"npv_env": { "abs": _aslist(env_npv) }} if env_npv is not None else {}),
                "corr":      { "abs": _aslist(corr_abs) },
            },
            "variations": {
                "statDown":  { "sf": _aslist_sf(statDown)  },
                "statUp":    { "sf": _aslist_sf(statUp)    },
                **({"eraDown": { "sf": _aslist_sf(eraDown) }, "eraUp": { "sf": _aslist_sf(eraUp) }} if era_abs is not None else {}),
                **({
                    "metDown":   { "sf": _aslist_sf(metDown)   },
                    "metUp":     { "sf": _aslist_sf(metUp)     },
                    "njetsDown": { "sf": _aslist_sf(njetsDown) },
                    "njetsUp":   { "sf": _aslist_sf(njetsUp)   },
                    "npvDown":   { "sf": _aslist_sf(npvDown)   },
                    "npvUp":     { "sf": _aslist_sf(npvUp)     },
                } if all_env_exist else {}),
                "corrDown":  { "sf": _aslist_sf(corrDown)  },
                "corrUp":    { "sf": _aslist_sf(corrUp)    },
                "totalDown": { "sf": _aslist_sf(totalDown) },
                "totalUp":   { "sf": _aslist_sf(totalUp)   },
            },
        },
    }

class PerVariableAccumulator:
    """Collect all categories for ONE variable (histname) and write one JSON file."""
    def __init__(self, histname: str):
        self.histname = histname
        self._cats: Dict[str, Dict[str, Any]] = {}

    def add_cat_block(self, cat: str, block: Dict[str, Any]):
        self._cats[cat] = block

    def save(self, outdir: str):
        os.makedirs(outdir, exist_ok=True)
        path = os.path.join(outdir, f"{self.histname}__complete.json")
        with open(path, "w") as f:
            json.dump(self._cats, f, indent=2)
        return path