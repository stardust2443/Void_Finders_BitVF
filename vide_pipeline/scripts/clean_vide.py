#!/usr/bin/env python3
"""
clean_vide.py

Harmonised cleaning of VIDE 2.0 voids: VIDE centres go through exactly the REVOLVER cleaning
(scripts/clean_voids_halo_revolver.py: 20 h^-1 Mpc border cut on centres, rescaling to delta = -0.79 by
counting haloes with the periodic KD-tree, largest-first TOUCH overlap removal). The functions are imported
from that script, not copied, so the two finders cannot drift apart.

  python vide_pipeline/scripts/clean_vide.py --test-revolver     # regression test first
  python vide_pipeline/scripts/clean_vide.py --sample 100P

Output: vide_pipeline/data/cleaned/cleaned_voids_halo_<sample>_touch.csv  (x, y, z, R_resc, R_native, void_id)
R_native is VIDE's own R_eff (basin volume), kept for the native comparison; it is NOT rescaled.
"""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'scripts'))
import clean_voids_halo_revolver as rev          # noqa: E402  (same functions and constants as REVOLVER)

RAW_DIR = os.path.abspath(os.path.join(HERE, '..', 'data', 'raw'))
OUT_DIR = os.path.abspath(os.path.join(HERE, '..', 'data', 'cleaned'))
HALO_DIR = os.path.join(REPO, 'data', 'halos', os.environ.get('HALO_SUBDIR', 'z0p00'))
BOX, BORDER_PAD, DELTA_TH, R_MAX_PROBE = rev.BOX, rev.BORDER_PAD, rev.DELTA_TH, rev.R_MAX_PROBE


def clean_centres(coords, extra, halos, criterion='touch'):
    """coords (N,3); extra: dict of per-void arrays carried through. Returns a DataFrame."""
    rho_mean = len(halos) / BOX ** 3
    kdtree = cKDTree(halos, boxsize=BOX)
    inside = np.all((coords >= BORDER_PAD) & (coords <= BOX - BORDER_PAD), axis=1)
    coords = coords[inside]
    extra = {k: v[inside] for k, v in extra.items()}
    n_border = len(coords)
    radii, valid = [], []
    for i, c in enumerate(coords):
        r = rev.rescale_single_void((c, kdtree, halos, rho_mean, DELTA_TH, R_MAX_PROBE))
        if r is not None and r > 0.0:
            radii.append(r)
            valid.append(i)
    coords, radii = coords[valid], np.array(radii)
    extra = {k: v[valid] for k, v in extra.items()}
    keep = rev.remove_overlaps(coords, radii, criterion=criterion)
    out = pd.DataFrame({'x': coords[keep, 0], 'y': coords[keep, 1], 'z': coords[keep, 2], 'R_resc': radii[keep]})
    for k, v in extra.items():
        out[k] = v[keep]
    stats = {'n_after_border': int(n_border), 'n_rescaled': int(len(radii)), 'n_cleaned': int(keep.sum())}
    return out, stats


def load_halos(sample):
    return np.load(os.path.join(HALO_DIR, f'halos_{sample}_xyz.npy'))     # same file and dtype as the REVOLVER cleaning


def clean_vide(sample='100P', criterion='touch'):
    raw = pd.read_csv(os.path.join(RAW_DIR, f'voids_raw_vide_{sample}.csv'))
    halos = load_halos(sample)
    t0 = time.time()
    out, st = clean_centres(raw[['x', 'y', 'z']].values, {'R_native': raw['radius'].values,
                                                           'void_id': raw['void_id'].values}, halos, criterion)
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, f'cleaned_voids_halo_{sample}_{criterion}.csv')
    out.to_csv(path, index=False)
    r = out['R_resc'].values
    print(f"[{sample}] VIDE raw {len(raw)} -> border {st['n_after_border']} -> rescaled {st['n_rescaled']} -> "
          f"{criterion} {st['n_cleaned']}  ({time.time() - t0:.0f} s)")
    print(f"  R_resc min/median/max = {r.min():.2f} / {np.median(r):.2f} / {r.max():.2f} h^-1 Mpc -> {path}")
    return path


def test_revolver(sample='100P'):
    """REVOLVER raw centres through this code must reproduce the existing REVOLVER cleaned catalogue."""
    cols = ['VoidID', 'x', 'y', 'z', 'R_eff', 'delta_min', 'delta_avg', 'lambda_v', 'DensRatio']
    raw = pd.read_csv(os.path.join(REPO, 'data', 'voids_halo_revolver', 'raw', sample, 'zobov-Voids_cat.txt'),
                      sep=r'\s+', comment='#', header=None, names=cols)
    out, st = clean_centres(raw[['x', 'y', 'z']].values, {}, load_halos(sample), 'touch')
    ref = pd.read_csv(os.path.join(REPO, 'data', 'voids_halo_revolver', 'cleaned', f'cleaned_voids_halo_{sample}_touch.csv'))
    assert len(out) == len(ref), f'count {len(out)} != reference {len(ref)}'
    d = np.max(np.abs(out[['x', 'y', 'z', 'R_resc']].values - ref[['x', 'y', 'z', 'R_resc']].values))
    assert d < 1e-6, f'max difference {d:.2e}'
    print(f'REVOLVER regression test PASSED: {len(out)} voids, max |diff| = {d:.1e}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--sample', default='100P')
    ap.add_argument('--criterion', default='touch', choices=['touch', 'center'])
    ap.add_argument('--test-revolver', action='store_true')
    a = ap.parse_args()
    if a.test_revolver:
        test_revolver(a.sample)
    else:
        clean_vide(a.sample, a.criterion)
