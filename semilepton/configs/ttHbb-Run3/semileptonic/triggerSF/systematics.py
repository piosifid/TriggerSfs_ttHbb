# systematics.py
import numpy as np

def stat_abs(unc_stat):
    return np.asarray(unc_stat)

def era_abs(sf_tot, sf_era_dict, lumi_frac_dict):
    # lumi-weighted average over eras vs tot
    eras = list(sf_era_dict.keys())
    weights = [lumi_frac_dict[e] for e in eras]
    sf_lumi = np.average([sf_era_dict[e] for e in eras], axis=0, weights=weights)
    return np.abs(sf_lumi - sf_tot)

def split_envelope_abs(sf_nom, sf_high=None, sf_low=None, env_maps=None):
    # Accept either high/low arrays OR precomputed env maps list
    if env_maps:
        return np.maximum.reduce([np.asarray(m) for m in env_maps])
    if sf_high is None or sf_low is None:
        return 0.0
    return np.maximum(np.abs(sf_high - sf_nom), np.abs(sf_low - sf_nom))

def corr_abs(sf, corr_value):
    # corr_value in config is d, use |1-d| as fractional uncertainty
    frac = abs(1.0 - float(corr_value))
    return frac * np.asarray(sf)

def combine_quadrature(*terms):
    tot = 0.0
    for t in terms:
        if t is None or t is False: 
            continue
        arr = np.asarray(t)
        tot = tot + arr*arr
    return np.sqrt(tot)
