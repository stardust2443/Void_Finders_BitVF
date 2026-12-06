#!/usr/bin/env python3
"""
clean_sif.py  (2026-12-06)

Harmonised cleaning of SIF/exodus voids (D17: the same cleaning for every finder). SIF centres go through exactly
the cleaning VIDE 2.0 and REVOLVER use: clean_centres() of vide_pipeline/scripts/clean_vide.py, which calls the
REVOLVER functions (20 h^-1 Mpc border cut on centres, rescaling to delta = -0.79 by counting haloes with the
periodic KD-tree, largest-first TOUCH overlap removal). Imported, not copied, so the finders cannot drift apart.

Because exodus already measures R where delta(<R) crosses the threshold on the tracers, at --threshold -0.79 the
rescaling should leave R almost unchanged and TOUCH should remove ~nothing (excursion-set forbids overlap). The
script reports both; a large change means the two radius definitions differ and must be understood first.

  HALO_SUBDIR=z0p00 python sif_pipeline/scripts/clean_sif.py --sample 100P

Output: sif_pipeline/data/cleaned[/<tag>]/cleaned_voids_halo_<sample>_<criterion>.csv
        (x, y, z, R_resc, R_native, void_id) -- the same columns as vide_pipeline/data/cleaned/
        sif_pipeline/data/cleaned[/<tag>]/clean_summary_<sample>_<criterion>.json
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'vide_pipeline', 'scripts'))
import clean_vide                                   # noqa: E402  (-> scripts/clean_voids_halo_revolver.py)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sample', default='100P')
    ap.add_argument('--halo-dir', default=os.environ.get('HALO_SUBDIR', 'z0p00'))
    ap.add_argument('--criterion', default='touch', choices=['touch', 'center'])
    ap.add_argument('--tag', default='')
    ap.add_argument('--native', action='store_true',
                    help="SIF's own radii: border cut + overlap removal only, no rescaling; written to data/native/ "
                         "with R_resc = R_native so scripts/bin_cleaned_finders.py bins it unchanged")
    a = ap.parse_args()

    raw_path = os.path.join(REPO, 'sif_pipeline', 'data', 'raw', a.tag, f'voids_raw_sif_{a.sample}.csv')
    out_dir = os.path.join(REPO, 'sif_pipeline', 'data', 'cleaned', a.tag)
    raw = pd.read_csv(raw_path)
    if a.native:
        rev = clean_vide.rev
        xyz = raw[['x', 'y', 'z']].values
        ins = np.all((xyz >= rev.BORDER_PAD) & (xyz <= rev.BOX - rev.BORDER_PAD), axis=1)
        sub = raw[ins].reset_index(drop=True)
        keep = rev.remove_overlaps(sub[['x', 'y', 'z']].values, sub['R_native'].values, criterion=a.criterion)
        out = pd.DataFrame({'x': sub['x'][keep], 'y': sub['y'][keep], 'z': sub['z'][keep],
                            'R_resc': sub['R_native'][keep], 'R_native': sub['R_native'][keep],
                            'void_id': sub['void_id'][keep]})
        nat_dir = os.path.join(REPO, 'sif_pipeline', 'data', 'native', a.tag)
        os.makedirs(nat_dir, exist_ok=True)
        path = os.path.join(nat_dir, f'cleaned_voids_halo_{a.sample}_{a.criterion}.csv')
        out.to_csv(path, index=False)
        print(f"[{a.sample}] SIF native: raw {len(raw)} -> border {int(ins.sum())} -> {a.criterion} {int(keep.sum())} "
              f"(R = SIF's own, delta(<R) = threshold on the continuous count) -> {os.path.relpath(path, REPO)}")
        return
    halos = np.load(os.path.join(REPO, 'data', 'halos', a.halo_dir, f'halos_{a.sample}_xyz.npy'))
    t0 = time.time()
    out, st = clean_vide.clean_centres(raw[['x', 'y', 'z']].values,
                                       {'R_native': raw['R_native'].values, 'void_id': raw['void_id'].values},
                                       halos, a.criterion)
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f'cleaned_voids_halo_{a.sample}_{a.criterion}.csv')
    out.to_csv(path, index=False)

    # native vs harmonised: how much did our rescaling and TOUCH change SIF's own catalogue?
    inside = np.all((raw[['x', 'y', 'z']].values >= clean_vide.BORDER_PAD) &
                    (raw[['x', 'y', 'z']].values <= clean_vide.BOX - clean_vide.BORDER_PAD), axis=1)
    rel = out['R_resc'].values / out['R_native'].values - 1.0
    summ = {'sample': a.sample, 'criterion': a.criterion, 'n_raw': int(len(raw)), 'n_raw_inside_border': int(inside.sum()),
            **st, 'n_removed_by_overlap': int(st['n_rescaled'] - st['n_cleaned']),
            'R_resc_over_R_native_minus_1': {'median': float(np.median(rel)), 'p01': float(np.percentile(rel, 1)),
                                             'p99': float(np.percentile(rel, 99)),
                                             'frac_abs_gt_1pc': float(np.mean(np.abs(rel) > 0.01))},
            'seconds': time.time() - t0}
    with open(os.path.join(out_dir, f'clean_summary_{a.sample}_{a.criterion}.json'), 'w') as f:
        json.dump(summ, f, indent=2)
    r = out['R_resc'].values
    print(f"[{a.sample}] SIF raw {len(raw)} -> border {st['n_after_border']} -> rescaled {st['n_rescaled']} -> "
          f"{a.criterion} {st['n_cleaned']}  ({summ['seconds']:.0f} s)")
    print(f"  R_resc min/median/max = {r.min():.2f} / {np.median(r):.2f} / {r.max():.2f} h^-1 Mpc -> {os.path.relpath(path, REPO)}")
    q = summ['R_resc_over_R_native_minus_1']
    print(f"  R_resc/R_native - 1: median {q['median']:+.2e}, 1-99 % [{q['p01']:+.2e}, {q['p99']:+.2e}], "
          f"|.| > 1 %: {100 * q['frac_abs_gt_1pc']:.2f} %;  removed by {a.criterion}: {summ['n_removed_by_overlap']}")


if __name__ == '__main__':
    main()
