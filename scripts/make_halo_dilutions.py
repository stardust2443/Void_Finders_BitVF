#!/usr/bin/env python3
"""
Random dilutions of one halo sample at fixed bias (2026-11-12, decision D07: compare void finders as the tracer
density decreases, with each finder's own calibrated F(b_eff sigma_8) line).
Dilutions are NESTED: one random permutation (fixed seed); the f-dilution keeps the first f*N haloes, so each
sparser sample is a subset of the denser ones (sample-variance noise in the density trend partly cancels).
Random selection leaves the bias unchanged in expectation; check with measure_beff_2pcf.py on the outputs.
Outputs data/halos/<zdir>_dil/halos_<sample>_d<fff>_xyz.{npy,dat} (fff = per-mille kept) + dilution_summary.json.
Usage: python3 scripts/make_halo_dilutions.py [--sample 100P] [--fractions 1 0.5 0.25 0.125 0.0625] [--seed 2026]
"""
import argparse, json, os
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
L = 1000.0

ap = argparse.ArgumentParser()
ap.add_argument('--zdir', default='z0p00'); ap.add_argument('--sample', default='100P')
ap.add_argument('--fractions', type=float, nargs='+', default=[1.0, 0.5, 0.25, 0.125, 0.0625])
ap.add_argument('--seed', type=int, default=2026)
ap.add_argument('--outdir', default=None, help='subdirectory of data/halos (default <zdir>_dil)')
ap.add_argument('--prefix', default=None, help='sample-name prefix (default: the parent sample, e.g. 100P -> 100P_d125)')
a = ap.parse_args()
X = np.load(os.path.join(ROOT, 'data', 'halos', a.zdir, f'halos_{a.sample}_xyz.npy'))
N = len(X); out = os.path.join(ROOT, 'data', 'halos', a.outdir or (a.zdir + '_dil')); os.makedirs(out, exist_ok=True)
perm = np.random.default_rng(a.seed).permutation(N)
summ = {'parent': a.sample, 'zdir': a.zdir, 'seed': a.seed, 'nested': True, 'n_parent': int(N), 'samples': {}}
prev = None
for f in sorted(a.fractions, reverse=True):
    n = int(round(f * N)); idx = np.sort(perm[:n]); v = X[idx]
    if prev is not None: assert np.isin(idx, prev).all()
    prev = idx
    name = f'{a.prefix or a.sample}_d{int(round(f * 1000)):03d}'
    np.save(os.path.join(out, f'halos_{name}_xyz.npy'), v.astype(np.float32))
    np.savetxt(os.path.join(out, f'halos_{name}_xyz.dat'), v, fmt='%.5f')
    nb = n / L ** 3
    summ['samples'][name] = {'fraction': f, 'n_halo': n, 'n_density': nb, 'mps': nb ** (-1 / 3)}
    print(f'{name:>12}: f = {f:<7} N = {n:>9,}  MPS = {nb ** (-1/3):5.1f} h^-1 Mpc')
json.dump(summ, open(os.path.join(out, 'dilution_summary.json'), 'w'), indent=2)
print('nested check passed; written to', out)
