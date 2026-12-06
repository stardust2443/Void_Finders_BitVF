#!/usr/bin/env python3
"""
Density test (D07, 2026-11-13): robustness of each finder + its calibration to decreasing tracer density.

For every finder and every random dilution of 100P (data/halos/z0p00_dil, b_eff unchanged by construction):
  1. FIXED calibration: F_pred = C_slope * x + C_offset from the finder's joint-JK line, x = b_eff sigma_8 of the
     parent 100P (taken from the line's own JK file, so calibration and test use the same x).
     chi2 of the diluted VSF against Vdn at the fiducial cosmology with F = F_pred
       - chi2_fixed      : data covariance only (Hartlap-corrected), nu = number of bins
       - chi2_fixed_marg : calibration uncertainty propagated (cov + J J^T var(F_pred), J = dm/dF)
  2. FREE F (diagnostic): best-fit F at that density -> Delta F / sigma = (F_fit - F_pred) / sqrt(s_fit^2 + s_pred^2),
     and chi2_free (nu = bins - 1). Separates a calibration shift (chi2_free fine, Delta F large) from a model
     failure (chi2_free bad too).
  3. Discreteness floor of the delta = -0.79 cleaning: R_floor = (3 / (4 pi 0.21 n))^(1/3) (~1.04 MPS); every cut is
     reported also in units of R_floor.
Cuts: a grid of R_min (default 18 20 22 24 27 30 33) for every sample; bins need >= VOID_MIN_COUNT voids (default 20).

Usage (Mac):
  python scripts/density_fixed_calibration.py \
      --line bitvf=data/halos/joint_jackknife_bias_z0_master.json \
      --line revolver=data/halos/joint_jackknife_bias_z0_revolver.json
Output: data/density_test/fixed_calibration_summary.json (+ table on stdout)
"""
import argparse, json, os, sys, math
import numpy as np
os.environ.setdefault('VOID_MIN_COUNT', '20')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from voidpipe.mcmc import load_halo, VdnModel, calibrate_bvoid, chi2_sf
from voidpipe.cosmology import halo_b_eff

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
DIL = ['100P_d1000', '100P_d500', '100P_d250', '100P_d125', '100P_d062']

ap = argparse.ArgumentParser()
ap.add_argument('--line', action='append', required=True, metavar='FINDER=JSON', help='finder=joint-JK json with the calibration line')
ap.add_argument('--samples', nargs='+', default=DIL)
ap.add_argument('--rmin', type=float, nargs='+', default=[18, 20, 22, 24, 27, 30, 33])
ap.add_argument('--parent', default='100P', help='sample whose x = b_eff sigma_8 is used for the dilutions')
ap.add_argument('--bgrid', type=float, nargs=2, default=(0.80, 2.40))
ap.add_argument('--summaries', nargs='+', default=['z0p00_dil'], help='data/halos subdirs with dilution_summary.json')
ap.add_argument('--out', default=os.path.join(ROOT, 'data', 'density_test', 'fixed_calibration_summary.json'))
a = ap.parse_args()

ap2 = None
summ = {}
for sub in a.summaries:                                     # merge sample -> {n_density, mps} from several dilution sets
    summ.update(json.load(open(os.path.join(ROOT, 'data', 'halos', sub, 'dilution_summary.json')))['samples'])
out = {'min_count': int(os.environ['VOID_MIN_COUNT']), 'parent': a.parent, 'rmin_grid': a.rmin, 'finders': {}}

for item in a.line:
    finder, path = item.split('=', 1)
    L = json.load(open(path))
    cs, co = L['line_full']; C = np.array(L['cov_line_jk'])
    x = float(dict(zip(L['samples'], L['x_full']))[a.parent])
    Fp = cs * x + co
    sFp = math.sqrt(x * x * C[0, 0] + C[1, 1] + 2 * x * C[0, 1])
    print(f"\n=== {finder}: line {cs:.4f} x + {co:.4f} (JK); x({a.parent}) = {x:.4f} -> F_pred = {Fp:.4f} +/- {sFp:.4f}  [{path}]")
    print(f"{'sample':11} {'MPS':>5} {'Rfl':>5} {'Rmin':>4} {'R/Rfl':>5} {'nb':>2} | {'chi2_fix':>8} {'p':>6} {'chi2_mrg':>8} {'p':>6} | "
          f"{'F_fit':>7} {'+/-':>6} {'chi2_fr':>7} {'p':>6} {'dF/sig':>6}")
    rows = []
    for s in a.samples:
        n = summ[s]['n_density']; mps = summ[s]['mps']; rfl = (3.0 / (4 * math.pi * 0.21 * n)) ** (1 / 3)
        model = VdnModel(halo_b_eff(s)); f = model.fid
        for r in a.rmin:
            try:
                dv = load_halo(s, 'touch', r, finder)
            except ValueError:
                continue                                   # no bin with enough voids above this cut
            m = model(f['Omega_m'], f['sigma8'], Fp, dv.r)
            if m is None:
                continue
            d = dv.y - m
            c2f = float(d @ dv.inv_cov @ d); nb = dv.p
            h = 1e-3
            mp, mm = model(f['Omega_m'], f['sigma8'], Fp + h, dv.r), model(f['Omega_m'], f['sigma8'], Fp - h, dv.r)
            J = (mp - mm) / (2 * h)
            covt = dv.cov + np.outer(J, J) * sFp ** 2
            c2m = float(d @ (dv.hartlap * np.linalg.inv(covt)) @ d)
            cal = calibrate_bvoid(dv, model, grid=tuple(a.bgrid))
            dF = (cal['b_void'] - Fp) / math.sqrt(cal['sigma'] ** 2 + sFp ** 2)
            row = {'sample': s, 'mps': mps, 'r_floor': rfl, 'rmin': r, 'rmin_over_floor': r / rfl, 'nbins': nb,
                   'chi2_fixed': c2f, 'p_fixed': chi2_sf(c2f, nb), 'chi2_fixed_marg': c2m, 'p_fixed_marg': chi2_sf(c2m, nb),
                   'F_fit': cal['b_void'], 'sigma_F_fit': cal['sigma'], 'chi2_free': cal['chi2'], 'nu_free': cal['nu'],
                   'p_free': cal['p_value'], 'dF_sigma': dF, 'F_at_grid_edge': cal['at_grid_edge']}
            rows.append(row)
            pf = cal['p_value'] if cal['p_value'] is not None else float('nan')
            print(f"{s:11} {mps:5.1f} {rfl:5.1f} {r:4.0f} {r / rfl:5.2f} {nb:2d} | {c2f:8.2f} {row['p_fixed']:6.3f} {c2m:8.2f} "
                  f"{row['p_fixed_marg']:6.3f} | {cal['b_void']:7.4f} {cal['sigma']:6.4f} {cal['chi2']:7.2f} {pf:6.3f} {dF:+6.1f}"
                  + ('  EDGE' if cal['at_grid_edge'] else ''), flush=True)
    out['finders'][finder] = {'line': [cs, co], 'cov_line': C.tolist(), 'line_file': path, 'x_parent': x,
                              'F_pred': Fp, 'sigma_F_pred': sFp, 'rows': rows}

os.makedirs(os.path.dirname(a.out), exist_ok=True)
json.dump(out, open(a.out, 'w'), indent=1)
print(f"\nwritten {a.out}")
