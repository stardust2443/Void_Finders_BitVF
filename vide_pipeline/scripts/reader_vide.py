#!/usr/bin/env python3
"""
reader_vide.py

Reader and validator for VIDE 2.0 void catalogues (periodic-box runs made in vide_runs/<sample>/).
VIDE 2.0 writes one catalogue, void_database.out (39 whitespace-separated columns, one header line).

Writes vide_pipeline/data/raw/voids_raw_vide_<sample>.csv and vide_summary_<sample>.json, after
checking the file against VIDE's own pruning log (void count), the radius definition
R_eff = (3 V / 4 pi)^(1/3), the box bounds and the contamination flags (must be 0 in a periodic box).

Usage: python vide_pipeline/scripts/reader_vide.py 100P
"""
import glob
import hashlib
import json
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
RUNS = os.path.join(REPO, 'vide_runs')
RAW_DIR = os.path.abspath(os.path.join(HERE, '..', 'data', 'raw'))
BOX = 1000.0
VIDE_COMMIT = '705dd38b9baaef0d810c4c1fe86fcfb29209cc22'   # vide_public master, 2026-11-10 (2.0 release)

# column indices in void_database.out (docs/file_formats.md of VIDE 2.0; header line of the file)
COLS = {'void_id': 0, 'is_contaminated': 1, 'is_central': 2, 'x': 3, 'y': 4, 'z': 5, 'volume': 7, 'radius': 8,
        'density_contrast': 12, 'max_extent': 13, 'num_part': 15, 'central_density': 19, 'core_density': 21,
        'num_zones': 24, 'ellipticity': 26}
N_COLS = 39


def locate(sample, runs=RUNS):
    run_dir = os.path.join(runs, sample)
    cats = sorted(glob.glob(os.path.join(run_dir, 'outputs', '*', 'sample_*', 'void_database.out')))
    if len(cats) != 1:
        raise FileNotFoundError(f'expected exactly one void_database.out under {run_dir}/outputs, found {len(cats)}')
    logs = sorted(glob.glob(os.path.join(run_dir, 'logs', '**', 'pruneVoids*.out'), recursive=True))
    return cats[0], (logs[0] if logs else None)


def read_vide_voids(sample='100P', runs=RUNS):
    cat, log = locate(sample, runs)
    a = np.loadtxt(cat, comments='#', ndmin=2)
    if a.shape[1] != N_COLS:
        raise ValueError(f'{cat}: {a.shape[1]} columns, expected {N_COLS} (VIDE format changed?)')
    df = pd.DataFrame({k: a[:, i] for k, i in COLS.items()})
    for k in ('void_id', 'is_contaminated', 'is_central', 'num_part', 'num_zones'):
        df[k] = df[k].astype(int)
    kept = None
    if log:
        m = re.search(r'Number kept:\s+(\d+)', open(log).read())
        kept = int(m.group(1)) if m else None
    with open(cat, 'rb') as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    meta = {'sample': sample, 'catalogue': os.path.relpath(cat, REPO), 'sha256': sha, 'vide_commit': VIDE_COMMIT,
            'n_voids': int(len(df)), 'n_kept_in_prune_log': kept}
    return df, meta


def validate(df, meta):
    n = len(df)
    if meta['n_kept_in_prune_log'] is not None:
        assert n == meta['n_kept_in_prune_log'], f"count {n} != prune log {meta['n_kept_in_prune_log']}"
    r_from_v = (3.0 * df['volume'].values / (4.0 * np.pi)) ** (1.0 / 3.0)
    dr = np.max(np.abs(r_from_v / df['radius'].values - 1.0))
    assert dr < 1e-5, f'radius is not (3V/4pi)^(1/3): max rel. diff {dr:.2e}'
    xyz = df[['x', 'y', 'z']].values
    assert xyz.min() >= 0.0 and xyz.max() <= BOX, f'centres outside [0, {BOX}]: {xyz.min()} .. {xyz.max()}'
    assert int(df['is_contaminated'].sum()) == 0, 'contaminated voids in a periodic box: box faces treated as edges?'
    assert df['void_id'].is_unique
    meta.update({'radius_min': float(df['radius'].min()), 'radius_median': float(df['radius'].median()),
                 'radius_max': float(df['radius'].max()), 'max_rel_diff_radius_vs_volume': float(dr),
                 'n_multi_zone': int((df['num_zones'] > 1).sum())})
    return meta


if __name__ == '__main__':
    sample = sys.argv[1] if len(sys.argv) > 1 else '100P'
    df, meta = read_vide_voids(sample)
    meta = validate(df, meta)
    os.makedirs(RAW_DIR, exist_ok=True)
    out = os.path.join(RAW_DIR, f'voids_raw_vide_{sample}.csv')
    df.to_csv(out, index=False)
    with open(os.path.join(RAW_DIR, f'vide_summary_{sample}.json'), 'w') as f:
        json.dump(meta, f, indent=2)
    print(f"[{sample}] {meta['n_voids']} VIDE voids (prune log: {meta['n_kept_in_prune_log']}); "
          f"R_eff {meta['radius_min']:.2f} / {meta['radius_median']:.2f} / {meta['radius_max']:.2f} (min/median/max); "
          f"multi-zone voids: {meta['n_multi_zone']}")
    print(f'Reader validation PASSED. Wrote {out}')
