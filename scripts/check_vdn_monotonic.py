#!/usr/bin/env python3
"""
check_vdn_monotonic.py  (2026-11-18)
Is the Vdn prediction monotonic in b_void (= F) where a calibration landed above 1.5, and is chi2(b_void) a single
clean minimum there? Engine notes (docs/methods.md): the model turns non-monotonic above ~1.5 (seen on DM). If dn/dlnR
in a bin turns over, F is degenerate (two b_void give the same prediction) and the fitted value cannot be trusted.

Default cases (rmin_scan_all.py, 18 Nov): BitVF B500_inf (R_min 27.5, F 1.839), VERSUS native 50P (R_min 34.8, F 2.243).
  python scripts/check_vdn_monotonic.py
Output: per case, per bin: direction of dn/dlnR vs b_void and where it turns over; chi2 local minima; verdict.
Written to data/rmin_scan/monotonicity_check.txt
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from voidpipe.cosmology import fiducial, halo_b_eff
from voidpipe.mcmc import load_halo, VdnModel, model_grid, chi2

CASES = [('bitvf', 'B500_inf', 27.5, None, 1.839), ('versus_native60', '50P', 34.8, -0.8, 2.243)]
f = fiducial(); out = []
OUT = os.path.join(HERE, '..', 'data', 'rmin_scan', 'monotonicity_check.txt')
for fd, s, rmin, dv_nl, F in CASES:
    dv = load_halo(s, 'touch', rmin, fd)
    model = VdnModel(halo_b_eff(s), f, delta_v_NL=dv_nl)
    b = np.arange(model.bmin + 0.01, 4.0, 0.002)
    M, gl = model_grid(model, f, b, dv.r)
    ok = np.all(np.isfinite(M), axis=1); b, M = b[ok], M[ok]
    out.append(f'== {fd} {s}  R_min {rmin}  F_fit {F}  delta_v {model.delta_v_NL}  bins {np.round(dv.r, 1).tolist()}  '
               f'grid {b[0]:.3f}-{b[-1]:.3f} ({len(b)} pts, {len(gl)} glitches filtered)')
    mono = True
    for j, r in enumerate(dv.r):
        dd = np.sign(np.diff(M[:, j])); idx = np.nonzero(dd)[0]; d = dd[idx]   # drop flat steps, keep positions
        turns = b[idx[1:][d[1:] != d[:-1]] + 1] if len(d) > 1 else []
        trend = 'flat' if len(d) == 0 else ('increasing' if d[0] > 0 else 'decreasing')
        out.append(f'   R {r:5.1f}: dn/dlnR {trend} in b_void' + (f'; TURNS at b_void = {", ".join(f"{t:.3f}" for t in turns[:4])}' if len(turns) else '; monotonic'))
        if len(turns) and np.min(np.abs(np.array(turns) - F)) < 1.0:
            mono = False
    c2 = np.array([chi2(dv, M[i]) for i in range(len(b))])
    mins = [i for i in range(1, len(c2) - 1) if c2[i] < c2[i - 1] and c2[i] <= c2[i + 1]]
    out.append('   chi2 local minima: ' + ', '.join(f'b {b[i]:.3f} (chi2 {c2[i]:.2f})' for i in mins[:6]) + f'  [nu = {dv.p - 1}]')
    cmin = c2[mins].min() if mins else np.inf
    rival = [i for i in mins if c2[i] < cmin + 9.0 and abs(b[i] - F) > 0.01]     # competing minima within 3 sigma
    out.append('   VERDICT: ' + ('OK: monotonic within 1 of F and no competing chi2 minimum (others > chi2_min + 9)'
                                  if mono and not rival else
                                  'NOT RELIABLE: model turns over within 1 of F and/or a competing chi2 minimum'))
txt = '\n'.join(out); print(txt)
os.makedirs(os.path.join(HERE, '..', 'data', 'rmin_scan'), exist_ok=True)
open(os.path.join(HERE, '..', 'data', 'rmin_scan', 'monotonicity_check.txt'), 'w').write(txt + '\n')
