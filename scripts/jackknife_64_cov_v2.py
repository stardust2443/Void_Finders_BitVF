#!/usr/bin/env python3
"""
jackknife_64_cov_v2.py  (Phase 0, 2026-11-07)

Corrected version of jackknife_64_cov.py. Identical method (64-region
leave-one-out jackknife, (N-1)/N covariance, Hartlap factor on the precision
matrix, same ForArun binning, same scale cuts) with TWO fixes:

  1. Normalisation. The cleaned catalogues (clean_voids_simple.py) keep only
     voids whose CENTRES are >= 20 h^-1 Mpc from every face of the 250 box,
     so centres live in [395, 605]^3. The VSF must be divided by that volume,
     V_eff = 210^3, not by 250^3 as in v1 (v1 data vectors were low by a
     factor (250/210)^3 = 1.687 in every bin). History: the thesis adopted
     250^3 empirically for the OLD cleaning (main.tex Boundary Treatment);
     the BitVF authors' prescription for the current simple cleaning is 210^3, and
     re-running the thesis L_eff sweep on the current catalogues gives best
     L_eff = 205-228. Use --cov-dir data/cov_jk_64 in the runners for 250^3.

  2. Jackknife regions tile the EFFECTIVE volume (4x4x4 cubes of side 52.5),
     so every leave-one-out volume is exactly (63/64) V_eff. In v1 they tiled
     the full 250 cube while voids only fill the central 210, so outer
     regions were partly empty but V_LOO was assumed constant.

Nothing else is changed, so any difference from v1 is due to these fixes
alone. Outputs go to data/cov_jk_64_v2/ with the same file names as v1
(data/cov_jk_64/ is left untouched). Each .dat also stores raw counts.

Usage:
    python scripts/jackknife_64_cov_v2.py
"""
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from voidpipe.config import load_config, get_geometry, vsf_bins  # noqa: E402

CLN = os.path.join(HERE, '..', 'data', 'cleaned_simple0')
OUT_DIR = os.path.join(HERE, '..', 'data', 'cov_jk_64_v2')

SUBSAMPLES = ['20p', '10p', '5p', '2_5p']
OVERLAPS = {'touch': 'OV00', 'center': 'OV05'}
RMIN_LIST = [6.0, 7.0, 8.0, 9.0, 10.0]

CFG = load_config()
GEOM = get_geometry('dm250', CFG)          # V_eff identical for every subsample
N_SIDE = int(CFG['jackknife']['n_side'])
N_JK = N_SIDE ** 3
EDGES, CENTRES, DLNR = vsf_bins('legacy_forarun', CFG)
V_EFF = GEOM.v_eff
V_LOO = V_EFF * (N_JK - 1) / N_JK


def load_catalogue(frac, overlap):
    path = os.path.join(CLN, f'cleaned_simple0_nrec50_cat_{frac}_{overlap}.csv')
    df = pd.read_csv(path)
    xyz = df[['x', 'y', 'z']].values
    geom = get_geometry('dm250', CFG, frac=frac)   # exact frame used by the cleaning
    assert abs(geom.v_eff - V_EFF) < 1e-6
    inside = geom.inside_centre_region(xyz)
    if not inside.all():
        raise ValueError(f'{path}: {np.sum(~inside)} void centres lie outside '
                         f'[{geom.centre_lo}, {geom.centre_hi}]^3 -- geometry '
                         f'in configs/run_config.json does not match the cleaning.')
    return path, xyz, df['R_resc'].values, geom


def jackknife(xyz, radii, geom):
    counts_full, _ = np.histogram(radii, bins=EDGES)
    vsf_full = counts_full / (V_EFF * DLNR)
    reg = geom.jk_region_ids(xyz, N_SIDE)
    loo = np.zeros((N_JK, len(CENTRES)))
    for k in range(N_JK):
        c_k, _ = np.histogram(radii[reg != k], bins=EDGES)
        loo[k] = c_k / (V_LOO * DLNR)
    return counts_full, vsf_full, loo, np.bincount(reg, minlength=N_JK)


def jk_cov(loo_cols):
    dev = loo_cols - loo_cols.mean(axis=0)
    return (N_JK - 1.0) / N_JK * dev.T @ dev


def hartlap(p):
    return (N_JK - p - 2.0) / (N_JK - 1.0)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    meta = {
        'script': 'jackknife_64_cov_v2.py', 'geometry': GEOM.__dict__,
        'v_eff': V_EFF, 'v_loo': V_LOO, 'n_jk': N_JK, 'binning': 'legacy_forarun',
        'dlnR': DLNR, 'rmin_list': RMIN_LIST, 'hartlap': '(N_jk - p - 2)/(N_jk - 1) on precision',
        'products': {},
    }
    print(f'V_eff = {V_EFF:.0f} (side {GEOM.side_eff}), V_LOO = {V_LOO:.0f}, N_jk = {N_JK}')
    for overlap, ov in OVERLAPS.items():
        loo_all, vsf_all = {}, {}
        for frac in SUBSAMPLES:
            path, xyz, radii, geom = load_catalogue(frac, overlap)
            counts, vsf, loo, per_region = jackknife(xyz, radii, geom)
            loo_all[frac], vsf_all[frac] = loo, vsf
            sig = np.sqrt(np.diag(jk_cov(loo)))
            out = pd.DataFrame({'r': CENTRES, 'vsf': vsf, 'err': sig, 'counts': counts})
            out = out[out['vsf'] > 0]
            name = f'vsf_64jk_nrec50_{frac}_{ov}.dat'
            out.to_csv(os.path.join(OUT_DIR, name), sep='\t', index=False, float_format='%.6e')
            meta['products'][name] = {'catalogue': os.path.relpath(path, os.path.join(HERE, '..')),
                                      'cleaning_box_lo': geom.box_lo,
                                      'n_voids_binned': int(counts.sum()),
                                      'min_voids_per_region': int(per_region.min())}
            print(f'[{ov}] {frac}: {int(counts.sum())} voids binned, '
                  f'voids/region min={per_region.min()} max={per_region.max()}')

        for rmin in RMIN_LIST:
            m = CENTRES >= rmin
            for frac in SUBSAMPLES:
                C = jk_cov(loo_all[frac][:, m])
                p = int(m.sum())
                np.save(os.path.join(OUT_DIR, f'cov_64jk_R{int(rmin)}_{frac}_{ov}.npy'), C)
                np.save(os.path.join(OUT_DIR, f'inv_cov_64jk_R{int(rmin)}_{frac}_{ov}.npy'),
                        hartlap(p) * np.linalg.inv(C))
            Cj = jk_cov(np.hstack([loo_all[f][:, m] for f in SUBSAMPLES]))
            pj = Cj.shape[0]
            np.save(os.path.join(OUT_DIR, f'cov_64jk_R{int(rmin)}_{ov}.npy'), Cj)
            np.save(os.path.join(OUT_DIR, f'inv_cov_64jk_R{int(rmin)}_{ov}.npy'),
                    hartlap(pj) * np.linalg.inv(Cj))
            print(f'[{ov}] Rmin={rmin:.0f}: p={int(m.sum())}/subsample, joint p={pj}, '
                  f'cond={np.linalg.cond(Cj):.2e}, Hartlap={hartlap(pj):.4f}')

    with open(os.path.join(OUT_DIR, 'metadata.json'), 'w') as f:
        json.dump(meta, f, indent=2)
    print(f'Wrote products + metadata.json to {os.path.relpath(OUT_DIR)}')


if __name__ == '__main__':
    main()
