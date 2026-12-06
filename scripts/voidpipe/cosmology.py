"""Fiducial ('true') cosmology and derived halo quantities.

Select the fiducial with the environment variable VOID_FIDUCIAL:
  aletheia  (default) - Aletheia Model 0, the simulation's actual cosmology
  planck18            - legacy values used before 2026-11-08 (for comparisons only)

configs/aletheia_derived.json (written by scripts/setup_aletheia_truth.py on a
machine with colossus) overrides sigma8 and provides halo b_eff values.
"""
import json
import os

from .config import load_config, _REPO

DERIVED_PATH = os.path.join(_REPO, 'configs', 'aletheia_derived.json')


def fiducial_name(name=None):
    name = (name or os.environ.get('VOID_FIDUCIAL', 'aletheia')).lower()
    if name not in ('aletheia', 'planck18'):
        raise ValueError(f"VOID_FIDUCIAL must be 'aletheia' or 'planck18', got {name!r}")
    return name


def _derived():
    if os.path.exists(DERIVED_PATH):
        with open(DERIVED_PATH) as f:
            return json.load(f)
    return {}


def fiducial(name=None, cfg=None):
    """Dict with Omega_m, sigma8, Omega_b, h, n_s, A_s, k_pivot, tau, name."""
    cfg = cfg or load_config()
    name = fiducial_name(name)
    fid = {k: v for k, v in cfg['fiducials'][name].items() if not k.startswith('_')}
    if name == 'aletheia':
        d = _derived()
        if 'sigma8' in d:
            fid['sigma8'] = float(d['sigma8'])
            fid['sigma8_source'] = d.get('sigma8_method', 'aletheia_derived.json')
        else:
            fid['sigma8_source'] = 'EH98 numpy estimate (run setup_aletheia_truth.py)'
    fid['name'] = name
    return fid


def halo_b_eff(sample, name=None, model='tinker10', cfg=None):
    """Effective linear bias of a halo sample under the chosen fiducial."""
    cfg = cfg or load_config()
    name = fiducial_name(name)
    if name == 'planck18':
        return float(cfg['halo_samples']['b_eff_planck18_legacy'][sample])
    d = _derived()
    if model == '2pcf' or sample not in d.get('b_eff', {}).get(model, {}):
        v = _beff_2pcf(sample)                      # measured (scripts/measure_beff_2pcf.py); default for new samples
        if v is not None:
            return v
    try:
        return float(d['b_eff'][model][sample])
    except KeyError:
        raise RuntimeError(f"No Aletheia b_eff for {sample}: run scripts/setup_aletheia_truth.py "
                           f"first (writes {DERIVED_PATH}).")


def _beff_2pcf(sample):
    """b_eff from the halo 2PCF: the most recent data/halos/beff_2pcf_*.json that contains the sample."""
    import glob, json, os
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
    for fn in sorted(glob.glob(os.path.join(root, 'data', 'halos', 'beff_2pcf_*.json')), key=os.path.getmtime, reverse=True):
        s = json.load(open(fn)).get('samples', {})
        if sample in s:
            return float(s[sample]['b_eff_xi'])
    return None


def halo_rmin(sample, cfg=None, finder='bitvf'):
    """R_min for a halo sample: cumulative samples in halo_samples.rmin, mass bins in halo_samples.rmin_bins.
    Other finders: halo_samples.rmin_<finder> (e.g. rmin_revolver) if present."""
    cfg = cfg or load_config()
    hs = cfg['halo_samples']
    if finder != 'bitvf':
        key = f'rmin_{finder}'
        if sample in hs.get(key, {}):
            return float(hs[key][sample])
        raise KeyError(f'No R_min for {finder} {sample}: add halo_samples.{key} in configs/run_config.json')
    if sample in hs.get('rmin', {}):
        return float(hs['rmin'][sample])
    if sample in hs.get('rmin_bins', {}):
        return float(hs['rmin_bins'][sample])
    raise KeyError(f'No R_min for {sample}: run the R_min scan and add it to halo_samples.rmin_bins in configs/run_config.json')
