#!/usr/bin/env python3
"""make_halo_shifts.py (2026-11-22) — check 1B for finders without an internal seed: random periodic translations of a
halo sample. A translation of a periodic box is an exact symmetry, so any change in the voids measures finder numerics
(grid alignment, tessellation sub-volume boundaries) only.
  python3 scripts/make_halo_shifts.py --sample 100P --seeds 1 2 3  -> data/halos/z0p00_shift/halos_100P_sh<k>_xyz.{npy,dat}"""
import argparse, json, os
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..')); L = 1000.0
ap = argparse.ArgumentParser(); ap.add_argument('--sample', default='100P'); ap.add_argument('--seeds', type=int, nargs='+', default=[1, 2, 3])
a = ap.parse_args()
X = np.load(os.path.join(ROOT, 'data', 'halos', 'z0p00', f'halos_{a.sample}_xyz.npy')).astype(np.float64)
out = os.path.join(ROOT, 'data', 'halos', 'z0p00_shift'); os.makedirs(out, exist_ok=True); summ = {}
for k in a.seeds:
    s = np.random.default_rng(k).uniform(0, L, 3)
    Y = np.mod(X + s, L); Y[Y >= L] = 0.0                    # float rounding can give exactly L
    back = np.mod(Y - s, L); d = np.abs(back - X); d = np.minimum(d, L - d)
    assert d.max() < 1e-6 and len(Y) == len(X)               # exact periodic translation, no halo lost
    name = f'{a.sample}_sh{k}'
    np.save(os.path.join(out, f'halos_{name}_xyz.npy'), Y.astype(np.float32))
    np.savetxt(os.path.join(out, f'halos_{name}_xyz.dat'), Y, fmt='%.5f')
    summ[name] = {'shift': s.tolist(), 'n_halo': len(Y)}; print(name, 'shift', np.round(s, 3))
json.dump(summ, open(os.path.join(out, 'shift_summary.json'), 'w'), indent=2)
