#!/usr/bin/env python3
"""
bin_cleaned_finders.py  (2026-11-18; decision D16: about 10 bins per fit, half-width bins if needed,
with enough voids per bin and a reliable covariance matrix)

VSF + spatial-jackknife covariance for the CLEANED catalogues of every finder (the same cleaning for all: rescaling
to delta = -0.79 + TOUCH), with a configurable bin width and number of JK regions:
  bins:  log-spaced centres R_BASE * exp(i * dlnR), dlnR = 0.11867 * --dlnr-factor (0.5 = half width), 8 <= R <= 60
  JK:    n_side^3 cubes over [0, 1000]^3 (n_side 4 -> 64 regions as before, 5 -> 125 regions of 200 h^-1 Mpc)
  V_eff = 960^3 (20 h^-1 Mpc border cut on centres, applied by the cleaning)
Output: data/vsf_bins/<tag>/<finder>/cov_jk_halo_<sample>_touch.npz  (same keys as the existing products, plus
n_jk, dlnr) ; load with VOID_BINNING=<tag> (voidpipe.mcmc.load_halo).

  python scripts/bin_cleaned_finders.py --dlnr-factor 0.5 --n-side 5          # tag half_jk125, all finders/samples
"""
import argparse, json, os
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..'))
BOX, PAD = 1000.0, 20.0
V_EFF = (BOX - 2 * PAD) ** 3
R_BASE, DLNR0 = 1.591446, 0.11867127167
CATS = {'bitvf': 'data/voids_halo/cleaned/cleaned_voids_halo_{s}_touch.csv',
        'revolver': 'data/voids_halo_revolver/cleaned/cleaned_voids_halo_{s}_touch.csv',
        'versus_harmonised': 'versus_pipeline/data/harmonised/cleaned_voids_versus_{s}_touch.csv',
        'vide': 'vide_pipeline/data/cleaned/cleaned_voids_halo_{s}_touch.csv'}
SAMPLES = ['100P', '75P', '50P', '30P', 'B30_50', 'B50_75', 'B75_100', 'B100_200', 'B200_500', 'B500_inf']


def bins(fac):
    d = DLNR0 * fac
    c = R_BASE * np.exp(np.arange(int(40 / fac)) * d)
    c = c[(c >= 8.0) & (c <= 60.0)]
    lc = np.log(c)
    return c, np.exp(np.append(lc - d / 2, lc[-1] + d / 2)), d


def product(xyz, R, centres, edges, d, n_side):
    nj = n_side ** 3
    w = BOX / n_side
    i = np.clip((xyz / w).astype(int), 0, n_side - 1)
    rid = (i[:, 0] * n_side + i[:, 1]) * n_side + i[:, 2]
    counts = np.histogram(R, edges)[0]
    full = counts / (V_EFF * d)
    v_loo = (nj - 1) / nj * V_EFF
    loo = np.array([np.histogram(R[rid != k], edges)[0] / (v_loo * d) for k in range(nj)])
    m = loo.mean(0)
    cov = (nj - 1) / nj * (loo - m).T @ (loo - m)
    return dict(bin_centers=centres, bin_edges=edges, counts=counts, dn_dlnR=full,
                sigma_poisson=np.sqrt(np.maximum(counts, 1)) / (V_EFF * d), sigma_jk=np.sqrt(np.diag(cov)),
                cov_full=cov, n_jk=nj, dlnr=d, v_eff=V_EFF)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dlnr-factor', type=float, default=0.5); ap.add_argument('--n-side', type=int, default=5)
    ap.add_argument('--tag', default=None); ap.add_argument('--finders', nargs='+', default=list(CATS))
    ap.add_argument('--samples', nargs='+', default=SAMPLES)
    ap.add_argument('--bitvf-dir', default=None, help='BitVF voids tree under data/ (e.g. voids_halo_nrec30_s42), default voids_halo')
    a = ap.parse_args()
    if a.bitvf_dir: CATS['bitvf'] = CATS['bitvf'].replace('voids_halo/', a.bitvf_dir + '/')
    tag = a.tag or f"{'half' if a.dlnr_factor == 0.5 else f'f{a.dlnr_factor:g}'}_jk{a.n_side ** 3}"
    centres, edges, d = bins(a.dlnr_factor)
    summary = {}
    for fd in a.finders:
        for s in a.samples:
            fn = os.path.join(REPO, CATS[fd].format(s=s))
            if not os.path.exists(fn):
                continue
            df = pd.read_csv(fn)
            p = product(df[['x', 'y', 'z']].values, df['R_resc'].values, centres, edges, d, a.n_side)
            out = os.path.join(REPO, 'data', 'vsf_bins', tag, fd); os.makedirs(out, exist_ok=True)
            np.savez(os.path.join(out, f'cov_jk_halo_{s}_touch.npz'), **p)
            summary[f'{fd}/{s}'] = {'n_voids': int(len(df)), 'counts': p['counts'].tolist()}
            n20 = p['counts'] >= 20
            print(f"[{tag}] {fd:17s} {s:9s} {len(df):6d} voids; bins with >= 20 voids: {n20.sum()} "
                  f"({centres[n20].min():.1f}-{centres[n20].max():.1f})")
    json.dump({'tag': tag, 'dlnr': d, 'n_jk': a.n_side ** 3, 'bin_centers': centres.tolist(), 'catalogues': summary},
              open(os.path.join(REPO, 'data', 'vsf_bins', tag, 'summary.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
