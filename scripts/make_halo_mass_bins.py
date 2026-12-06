#!/usr/bin/env python3
"""
Disjoint (differential) halo mass bins from the cumulative Aletheia files (2026-11-10).
Bins are set differences of the cumulative samples, matched on positions (rounded to 1 h^-1 kpc), so they follow
exactly the files' own mass thresholds (file names: minimum mass in 1e10 units) and need no mass parsing:
  B30_50 = 30P \\ 50P,  B50_75 = 50P \\ 75P,  B75_100 = 75P \\ 100P,  B100 = 100P
Checks: bins are disjoint, their union is 30P, and each count equals the difference of the cumulative counts.
Optional --split100 EDGES: split 100P by particle number using its own clean masses (data/halos/masses/mass_100P.npy).
Outputs data/halos/{zdir}_bins/halos_{bin}_xyz.{npy,dat}.
Usage: python3 scripts/make_halo_mass_bins.py [--zdir z0p00] [--split100 100 200 500]
"""
import argparse, os, json
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
MP = 2.619234e10


def key(x):
    q = np.rint(np.asarray(x, np.float64) * 1e3).astype(np.int64)        # 1 h^-1 kpc, < 2^20 per axis
    return (q[:, 0] << 40) | (q[:, 1] << 20) | q[:, 2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--zdir', default='z0p00')
    ap.add_argument('--split100', type=float, nargs='*', default=None, help='particle-number edges for 100P, e.g. 100 200 500')
    a = ap.parse_args()
    src = os.path.join(ROOT, 'data', 'halos', a.zdir); out = os.path.join(ROOT, 'data', 'halos', a.zdir + '_bins')
    os.makedirs(out, exist_ok=True)
    X = {s: np.load(os.path.join(src, f'halos_{s}_xyz.npy')) for s in ('30P', '50P', '75P', '100P')}
    K = {s: key(v) for s, v in X.items()}
    for s, k in K.items():
        assert len(np.unique(k)) == len(k), f'{s}: position keys not unique at 1 kpc'
    pairs = [('B30_50', '30P', '50P'), ('B50_75', '50P', '75P'), ('B75_100', '75P', '100P')]
    bins = {}
    for name, big, small in pairs:
        assert np.isin(K[small], K[big]).all(), f'{small} not contained in {big}'
        sel = ~np.isin(K[big], K[small]); bins[name] = X[big][sel]
        assert sel.sum() == len(K[big]) - len(K[small])
    bins['B100'] = X['100P']
    allk = np.concatenate([key(v) for v in bins.values()])
    assert len(np.unique(allk)) == len(allk) == len(K['30P']), 'bins overlap or do not cover 30P'
    if a.split100:
        m = np.load(os.path.join(ROOT, 'data', 'halos', 'masses', 'mass_100P.npy'))
        assert len(m) == len(X['100P']), 'mass_100P not aligned with 100P positions'
        n = m / MP; edges = list(a.split100) + [np.inf]
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = (n >= lo) & (n < hi)
            bins[f'B{int(lo)}_{"inf" if hi == np.inf else int(hi)}'] = X['100P'][sel]
    summary = {}
    for name, v in bins.items():
        np.save(os.path.join(out, f'halos_{name}_xyz.npy'), v.astype(np.float32))
        np.savetxt(os.path.join(out, f'halos_{name}_xyz.dat'), v, fmt='%.5f')
        nb = len(v) / 1e9
        summary[name] = {'n_halo': int(len(v)), 'n_density': nb, 'mps': nb ** (-1 / 3)}
        print(f'{name:>10}: N = {len(v):>9,}  n = {nb:.2e}  MPS = {nb ** (-1/3):5.1f} h^-1 Mpc')
    json.dump(summary, open(os.path.join(out, 'bins_summary.json'), 'w'), indent=2)
    print('checks passed; written to', out)


if __name__ == '__main__':
    main()
