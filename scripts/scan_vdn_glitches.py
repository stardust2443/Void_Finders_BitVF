#!/usr/bin/env python3
"""
scan_vdn_glitches.py  (2026-11-17)
Maps the isolated wrong values of CBL's Vdn size function found on 16 Nov (R = 27.46: -64 % at b_void 1.4800,
+1.4 % at 1.4618, Aletheia fiducial, b_eff of 100P). For each radius it evaluates the model on a fine b_void grid
and flags points that deviate from the median of their two neighbours by more than --tol (relative).
Run the SAME command on two builds (Mac, cluster) and compare the output files:
  python scripts/scan_vdn_glitches.py --out data/vdn_glitch_scan_mac.txt
  python3 scripts/scan_vdn_glitches.py --out data/vdn_glitch_scan_cluster.txt          (cluster, with CBL_HOME set)
"""
import argparse, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from voidpipe.cosmology import fiducial, halo_b_eff
from voidpipe.mcmc import VdnModel

ap = argparse.ArgumentParser()
ap.add_argument('--b', type=float, nargs=3, default=(0.85, 2.40, 0.0002), metavar=('LO', 'HI', 'STEP'))
ap.add_argument('--radii', type=float, nargs='+', default=[8.38, 10.63, 13.47, 17.08, 21.66, 24.39, 27.46, 30.92, 39.20, 49.71])
ap.add_argument('--sample', default='100P')
ap.add_argument('--tol', type=float, default=2e-3)
ap.add_argument('--out', default=None)
a = ap.parse_args()
f = fiducial(); model = VdnModel(halo_b_eff(a.sample), f)
r = np.array(a.radii); b = np.arange(a.b[0], a.b[1] + a.b[2] / 2, a.b[2])
t0 = time.time()
M = np.full((len(b), len(r)), np.nan)
for i, bv in enumerate(b):
    m = model(f['Omega_m'], f['sigma8'], bv, r)
    if m is not None:
        M[i] = m
lines = [f'# CBL_HOME={os.environ.get("CBL_HOME", "?")}  sample={a.sample} b_eff={model.b_eff:.4f}  '
         f'fiducial={f["name"]}  grid {b[0]:.4f}-{b[-1]:.4f} step {a.b[2]:g} ({len(b)} points x {len(r)} radii, {time.time() - t0:.0f} s)',
         '# b_void  R  model  neighbour_median  rel_dev']
n_bad = 0
for i in range(1, len(b) - 1):
    for j in range(len(r)):
        w = M[i - 1:i + 2, j]
        if not np.all(np.isfinite(w)):
            continue
        med = np.median(w)
        dev = M[i, j] / med - 1.0
        if abs(dev) > a.tol:
            n_bad += 1
            lines.append(f'{b[i]:.4f} {r[j]:6.2f} {M[i, j]:.6e} {med:.6e} {dev:+.4f}')
nan_rows = int(np.sum(~np.all(np.isfinite(M), axis=1)))
lines.insert(2, f'# flagged points: {n_bad} of {(len(b) - 2) * len(r)}; b_void values with no model (None/NaN): {nan_rows}')
txt = '\n'.join(lines)
print(txt if n_bad < 60 else '\n'.join(lines[:63]) + f'\n... ({n_bad} flagged; full list in the output file)')
if a.out:
    open(a.out, 'w').write(txt + '\n'); print('written', a.out)
