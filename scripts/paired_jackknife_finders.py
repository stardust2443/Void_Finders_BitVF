#!/usr/bin/env python3
"""
paired_jackknife_finders.py  (2026-11-16)

Paired spatial jackknife of the F (= b_void) difference between two void finders on the SAME halo sample.
Both cleaned catalogues come from the same box, so their F values are correlated; the error on
F_A - F_B must come from removing the SAME 64 regions (4x4x4 cubes of 250 h^-1 Mpc) from both.

  - common bin set: bins with R >= --rmin and >= VOID_MIN_COUNT (default 20) voids in BOTH finders,
  - F_k for each finder: b_void recalibrated at the truth on the leave-one-out VSF, with that finder's
    full-box JK covariance kept fixed (same convention as joint_jackknife_bias.py),
  - output: F_A, F_B on the common bins, chi2 of each, JK sigma of each, their correlation, and
    Delta F = F_A - F_B with its paired JK error.

Usage (Mac, CBL needed, ~1-2 min):
  python scripts/paired_jackknife_finders.py --sample 100P --finders vide revolver --rmin 20
"""
import argparse, json, os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from voidpipe.cosmology import fiducial, halo_b_eff          # noqa: E402
from voidpipe.mcmc import VdnModel, chi2, DataVector         # noqa: E402
from joint_jackknife_bias import calib, region_id, jk_cov, V_EFF, V_LOO, DLNR   # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, '..'))


def products(finder, sample):
    """(cleaned catalogue, covariance npz) of a finder; all share bins, V_eff and the TOUCH cleaning."""
    base = {'bitvf': os.path.join(ROOT, 'data', os.environ.get('VOIDS_HALO_DIR', 'voids_halo')),
            'revolver': os.path.join(ROOT, 'data', 'voids_halo_revolver'),
            'vide': os.path.join(ROOT, 'vide_pipeline', 'data')}[finder]
    return (os.path.join(base, 'cleaned', f'cleaned_voids_halo_{sample}_touch.csv'),
            os.path.join(base, 'cov', f'cov_jk_halo_{sample}_touch.npz'))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sample', default='100P')
    ap.add_argument('--finders', nargs=2, default=['vide', 'revolver'], choices=['bitvf', 'revolver', 'vide'])
    ap.add_argument('--rmin', type=float, default=20.0)
    ap.add_argument('--out-dir', default=os.path.join(ROOT, 'data', 'finder_pairs'))
    a = ap.parse_args()
    min_count = int(os.environ.get('VOID_MIN_COUNT', '20'))
    f = fiducial()
    model = VdnModel(halo_b_eff(a.sample), f)

    cat, cov = {}, {}
    for fd in a.finders:
        c, n = products(fd, a.sample)
        cat[fd], cov[fd] = pd.read_csv(c), np.load(n)
    r_all = cov[a.finders[0]]['bin_centers']
    assert np.allclose(r_all, cov[a.finders[1]]['bin_centers']), 'finders do not share the VSF bins'
    m = (r_all >= a.rmin) & (cov[a.finders[0]]['counts'] >= min_count) & (cov[a.finders[1]]['counts'] >= min_count)
    if m.sum() < 2:
        raise SystemExit(f'only {m.sum()} common bin(s) with R >= {a.rmin:g} and >= {min_count} voids in both finders')
    r = r_all[m]
    lc = np.log(r_all); edges_all = np.exp(np.append(lc - DLNR / 2, lc[-1] + DLNR / 2))
    print(f"[{a.sample}] {a.finders[0]} vs {a.finders[1]}: common bins R = {np.round(r, 1).tolist()} (R_min {a.rmin:g}, >= {min_count} voids in both)")

    res = {'sample': a.sample, 'finders': a.finders, 'rmin': a.rmin, 'min_count': min_count, 'bins': r.tolist(), 'fiducial': f['name']}
    F_loo = {}
    for fd in a.finders:
        xyz, R = cat[fd][['x', 'y', 'z']].values, cat[fd]['R_resc'].values
        full = (np.histogram(R, edges_all)[0] / (V_EFF * DLNR))[m]
        assert np.allclose(full, cov[fd]['dn_dlnR'][m]), f'{fd}: catalogue and covariance file disagree'
        rid = region_id(xyz)
        loo = np.array([(np.histogram(R[rid != k], edges_all)[0] / (V_LOO * DLNR))[m] for k in range(64)])
        dv = DataVector(r, full, cov[fd]['cov_full'][np.ix_(m, m)], 64, f'halo_{fd}_{a.sample}_touch_common')
        b0 = calib(dv, full, model, f, 1.60, half=0.80, step=0.005)
        b0 = calib(dv, full, model, f, b0)
        c2 = chi2(dv, model(f['Omega_m'], f['sigma8'], b0, r))
        F_loo[fd] = np.array([calib(dv, loo[k], model, f, b0, half=0.15) for k in range(64)])
        sig = float(np.sqrt(jk_cov(F_loo[fd][:, None])[0, 0]))
        res[fd] = {'F': b0, 'sigma_jk': sig, 'chi2': float(c2), 'nu': int(m.sum() - 1),
                   'counts': cov[fd]['counts'][m].tolist()}
        print(f"  {fd:9s} F = {b0:.4f} +- {sig:.4f} (JK)   chi2/nu = {c2:.2f}/{m.sum() - 1}   counts {cov[fd]['counts'][m].tolist()}")

    A, B = a.finders
    C = jk_cov(np.column_stack([F_loo[A], F_loo[B]]))
    rho = C[0, 1] / np.sqrt(C[0, 0] * C[1, 1])
    dF = res[A]['F'] - res[B]['F']
    s_pair = float(np.sqrt(jk_cov((F_loo[A] - F_loo[B])[:, None])[0, 0]))
    s_ind = float(np.sqrt(C[0, 0] + C[1, 1]))
    res.update({'corr_F': float(rho), 'delta_F': float(dF), 'sigma_delta_paired': s_pair, 'sigma_delta_if_independent': s_ind,
                'n_sigma_paired': float(dF / s_pair), 'F_loo': {k: v.tolist() for k, v in F_loo.items()}})
    print(f"  correlation of F between finders (JK): {rho:+.3f}")
    print(f"  Delta F ({A} - {B}) = {dF:+.4f} +- {s_pair:.4f} (paired JK) = {dF / s_pair:+.1f} sigma   "
          f"[independent errors would give +- {s_ind:.4f}, {dF / s_ind:+.1f} sigma]")
    os.makedirs(a.out_dir, exist_ok=True)
    fn = os.path.join(a.out_dir, f'paired_jk_{a.sample}_{A}_vs_{B}_R{a.rmin:g}.json')
    json.dump(res, open(fn, 'w'), indent=2)
    print('written', fn)


if __name__ == '__main__':
    main()
