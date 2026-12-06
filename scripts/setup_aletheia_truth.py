#!/usr/bin/env python3
"""
setup_aletheia_truth.py  (2026-11-08)

Derives the Aletheia "truth" quantities that the pipeline needs and writes
configs/aletheia_derived.json (read by scripts/voidpipe/cosmology.py):

  1. sigma8 of Aletheia Model 0 from its defining amplitude sigma12 = 0.825
     (Esposito et al. 2024): sigma8 = sigma12 * sigma(8 Mpc/h) / sigma(12 Mpc),
     with 12 Mpc = 12 h Mpc/h. Uses colossus (EH98), and CAMB too if installed.
  2. Effective linear bias b_eff of the four halo samples (Tinker10 and Sheth01,
     mdef = 200m, i.e. M200b) at the Aletheia cosmology, using EXACT masses
     (voidpipe.halos.read_halo_sample). Masses in the files are already in
     h^-1 Msun, so they are NOT multiplied by h (analyze_halo_catalogs.py did,
     and also mis-parsed ~8% of 75P/50P/30P masses).
  3. For comparison, the legacy b_eff recipe (Planck18 cosmology, masses * h,
     buggy parser) so the size of each correction is visible.

Exact masses are cached in data/halos/masses/ (mass_<sample>.npy) after the first run.

Run on the Mac (no colossus needed):
    python scripts/setup_aletheia_truth.py
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from voidpipe.config import load_config                      # noqa: E402
from voidpipe.cosmology import DERIVED_PATH                   # noqa: E402
from voidpipe.halos import read_halo_sample, PARTICLE_MASS    # noqa: E402

from voidpipe.lss import LinearPower, mean_bias as _mean_bias  # noqa: E402  (numpy; reproduces colossus EH98 + Tinker10)

CFG = load_config()
ALE = CFG['fiducials']['aletheia']
P18 = CFG['fiducials']['planck18']
DATA_DIR = os.path.join(HERE, '..', 'AletheiaForArun', 'z0p00')
SAMPLES = ['100P', '75P', '50P', '30P']


def power(p, sigma8):
    return LinearPower(p['Omega_m'], p['Omega_b'], p['h'], p['n_s'], sigma8)


def sigma8_from_sigma12():
    lp = power(ALE, 0.8)
    ratio = lp.sigma(8.0) / lp.sigma(12.0 * ALE['h'])
    out = {'eh98_numpy': float(ALE['sigma12'] * ratio)}
    try:
        from colossus.cosmology import cosmology as cc
        c = cc.setCosmology('ale_chk', {'flat': True, 'H0': 100 * ALE['h'], 'Om0': ALE['Omega_m'],
                                        'Ob0': ALE['Omega_b'], 'sigma8': 0.8, 'ns': ALE['n_s']})
        out['colossus_eh98'] = float(ALE['sigma12'] * c.sigma(8.0, 0.0) / c.sigma(12.0 * ALE['h'], 0.0))
    except Exception as e:
        out['colossus'] = f'not available ({type(e).__name__})'
    try:
        import camb
        pars = camb.CAMBparams()
        pars.set_cosmology(H0=100 * ALE['h'], ombh2=0.02244, omch2=0.1206, mnu=0.0, omk=0.0)
        pars.InitPower.set_params(As=ALE['A_s'], ns=ALE['n_s'])
        pars.set_matter_power(redshifts=[0.0], kmax=20.0)
        out['camb_sigma8_from_As'] = float(camb.get_results(pars).get_sigma8_0())
    except Exception as e:
        out['camb'] = f'not available ({type(e).__name__})'
    return out


def masses(sample):
    cache = os.path.join(HERE, '..', 'data', 'halos', 'masses', f'mass_{sample}.npy')
    if os.path.exists(cache):
        return np.load(cache), {'source': 'cache'}
    _, m, diag = read_halo_sample(sample, DATA_DIR)
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    np.save(cache, m)
    return m, diag


def legacy_parse_masses(path):
    """Reproduce analyze_halo_catalogs.parse_line_fixed (for the comparison only)."""
    out = []
    with open(path) as f:
        for line in f:
            if "M200b" in line:
                line = line.split("M200b")[-1]
            t = line.strip().split()
            if len(t) == 7:
                out.append(float(t[6]))
            elif len(t) == 6:
                s = t[5]; d = s.find('.')
                if d != -1:
                    try:
                        out.append(float(s[d + 3:]))
                    except ValueError:
                        pass
    return np.array(out)


def main():
    t0 = time.time()
    s8 = sigma8_from_sigma12()
    print('sigma8 of Aletheia Model 0 from sigma12 = 0.825:', s8)
    sigma8 = s8['eh98_numpy']
    files = {'100P': 'halos_100P_262e10.dat', '75P': 'halos_75P_196e10.dat',
             '50P': 'halos_50P_131e10.dat', '30P': 'halos_30P_78e10.dat'}
    derived = {'sigma8': sigma8, 'sigma8_method': 'EH98 (numpy, voidpipe.lss): 0.825 * sigma(8 Mpc/h)/sigma(12 Mpc)',
               'sigma8_checks': s8, 'particle_mass_h': PARTICLE_MASS,
               'b_eff': {'tinker10': {}, 'sheth01': {}}, 'n_halo': {}, 'mps': {}, 'diagnostics': {},
               'legacy_recipe_b_eff_tinker10': {}, 'b_eff_aletheia_but_masses_times_h': {},
               'b_eff_planck18_correct_masses': {}}
    ale, p18 = power(ALE, sigma8), power(P18, P18['sigma8'])
    rng = np.random.default_rng(0)
    for s in SAMPLES:
        m, diag = masses(s)
        derived['n_halo'][s] = int(len(m))
        derived['mps'][s] = float((1000.0 ** 3 / len(m)) ** (1 / 3))
        derived['diagnostics'][s] = diag
        for model in ('tinker10', 'sheth01'):
            derived['b_eff'][model][s] = _mean_bias(m, ale, model)
        derived['b_eff_aletheia_but_masses_times_h'][s] = _mean_bias(m * ALE['h'], ale)
        derived['b_eff_planck18_correct_masses'][s] = _mean_bias(m, p18)
        ml = legacy_parse_masses(os.path.join(DATA_DIR, files[s])) * P18['h']
        derived['legacy_recipe_b_eff_tinker10'][s] = _mean_bias(rng.choice(ml, size=min(100000, len(ml)), replace=False), p18)
        print(f"{s}: N={len(m)}  MPS={derived['mps'][s]:.3f}  b_Tinker10={derived['b_eff']['tinker10'][s]:.4f}  "
              f"b_Sheth01={derived['b_eff']['sheth01'][s]:.4f}")

    thesis = CFG['halo_samples']['b_eff_planck18_legacy']
    print('\nTinker10 b_eff   thesis   legacy-recomputed | Planck18+correct masses | Aletheia+masses*h | Aletheia (correct)')
    for s in SAMPLES:
        print(f"  {s:5s}        {thesis[s]:.4f}   {derived['legacy_recipe_b_eff_tinker10'][s]:.4f}"
              f"            |   {derived['b_eff_planck18_correct_masses'][s]:.4f}               |"
              f"   {derived['b_eff_aletheia_but_masses_times_h'][s]:.4f}          |   {derived['b_eff']['tinker10'][s]:.4f}")
    derived['generated'] = time.strftime('%Y-%m-%d %H:%M')
    with open(DERIVED_PATH, 'w') as f:
        json.dump(derived, f, indent=2)
    print(f'\nWrote {DERIVED_PATH}  ({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
