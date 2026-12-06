#!/usr/bin/env python3
"""
Joint spatial jackknife of the bias relation F(b_eff sigma_8) = C_slope x + C_offset across the four nested
BitVF z=0 halo samples (decision D02, 2026-11-10). The SAME 64 regions (4x4x4 cubes of 250 h^-1 Mpc, as in
scripts/bin_voids_halo.py) are removed for all samples and for both quantities:
  - F_k: b_void recalibrated at the truth on the leave-one-out VSF (full-box JK covariance kept fixed),
  - x_k = b_eff,k sigma_8: b_eff from the 2PCF with region k masked (xi = IFFT|F(dW)|^2 / IFFT|F(W)|^2),
then a weighted line fit per resample. Outputs: 8x8 JK covariance/correlation of (F, x), JK covariance of
(C_slope, C_offset), the pivot where their correlation vanishes, and the same at x0 = 0.87.
Note: F and b_eff here use a coarser 2PCF grid (default 256^3) than measure_beff_2pcf.py (512^3); the
central values are reported for both grids, the covariance uses the JK resamples.

Usage (Mac): python scripts/joint_jackknife_bias.py [--ngrid 256] [--skip-F]   (~10-20 min)
"""
import argparse, json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from voidpipe.cosmology import fiducial, halo_rmin
from voidpipe.lss import LinearPower
from voidpipe.mcmc import load_halo, VdnModel, chi2, DataVector, model_grid
from measure_beff_2pcf import cic, kgrid, rbins_of_grid, binned, plin_on_grid

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
BOX, PAD, NSUB = 1000.0, 20.0, 4
WSUB = BOX / NSUB
FINDER = 'bitvf'
V_EFF = (BOX - 2 * PAD) ** 3; V_LOO = 63.0 / 64.0 * V_EFF
R_BASE, DLNR = 1.591446, 0.11867127167
SAMPLES = ['100P', '75P', '50P', '30P']
HALO_DIR = 'z0p00'


def region_id(xyz):
    i = np.clip((xyz / WSUB).astype(int), 0, NSUB - 1)
    return i[:, 0] * NSUB * NSUB + i[:, 1] * NSUB + i[:, 2]


def loo_vsf(sample, dv):
    """dn/dlnR in the data-vector bins for the full box and each of the 64 leave-one-out resamples."""
    import pandas as pd
    path = {'bitvf': os.path.join(ROOT, 'data', os.environ.get('VOIDS_HALO_DIR', 'voids_halo'), 'cleaned', f'cleaned_voids_halo_{sample}_touch.csv'),
            'revolver': os.path.join(ROOT, 'data', 'voids_halo_revolver', 'cleaned', f'cleaned_voids_halo_{sample}_touch.csv'),
            'versus_harmonised': os.path.join(ROOT, 'versus_pipeline', 'data', 'harmonised', f'cleaned_voids_versus_{sample}_touch.csv'),
            'vide': os.path.join(ROOT, 'vide_pipeline', 'data', 'cleaned', f'cleaned_voids_halo_{sample}_touch.csv')}[FINDER]
    df = pd.read_csv(path)
    xyz, R = df[['x', 'y', 'z']].values, df['R_resc'].values
    dl = float(np.log(dv.r[1] / dv.r[0])) if len(dv.r) > 1 else DLNR      # bin width of the data vector (half bins: 0.0593)
    lc = np.log(dv.r); edges = np.exp(np.append(lc - dl / 2, lc[-1] + dl / 2))
    nj = NSUB ** 3; v_loo = (nj - 1) / nj * V_EFF
    full = np.histogram(R, edges)[0] / (V_EFF * dl)
    rid = region_id(xyz)
    loo = np.array([np.histogram(R[rid != k], edges)[0] / (v_loo * dl) for k in range(nj)])
    return full, loo


def calib(dv, y, model, f, b0, half=0.06, step=0.0005):
    """b_void minimising chi2 for data y (fixed covariance), searched around b0, parabolic refinement."""
    b = np.arange(b0 - half, b0 + half + step / 2, step)
    M, _ = model_grid(model, f, b, dv.r)     # isolated CBL Vdn glitches removed (median of 3 along b_void), 2026-11-16
    d_ = DataVector(dv.r, y, dv.cov, dv.n_jk, dv.label)
    c = np.array([chi2(d_, M[i]) if np.all(np.isfinite(M[i])) else np.inf for i in range(len(b))])
    i = int(np.argmin(c))
    if i in (0, len(b) - 1):
        print(f"  WARNING: b_void minimum at the search edge ({b[i]:.4f}, range {b[0]:.3f}-{b[-1]:.3f})", flush=True)
    if 0 < i < len(b) - 1 and np.all(np.isfinite(c[i - 1:i + 2])):
        d = c[i - 1] - 2 * c[i] + c[i + 1]
        if d > 0:
            return float(b[i] + 0.5 * step * (c[i - 1] - c[i + 1]) / d)
    return float(b[i])


def beff_loo(sample, n, lp, edges, use):
    xyz = np.load(os.path.join(ROOT, 'data', 'halos', HALO_DIR, f'halos_{sample}_xyz.npy')).astype(np.float64)
    cnt = cic(xyz, n, BOX); d = BOX / n
    kx, ky, kz = kgrid(n, d)
    PL, _ = plin_on_grid(lp, kx, ky, kz)
    # the masked estimator below does not deconvolve the CIC window, so apply it to the linear P(k) too
    PL = PL * (np.sinc(kx * d / (2 * np.pi)) * np.sinc(ky * d / (2 * np.pi)) * np.sinc(kz * d / (2 * np.pi))) ** 4
    idx = rbins_of_grid(n, d, edges); nb = len(edges) - 1
    xi_l = binned(np.fft.irfftn(PL, s=(n, n, n), axes=(0, 1, 2)) * n ** 3 / BOX ** 3, idx, nb)
    c = (np.arange(n) + 0.5) * d
    cid = np.clip((c / WSUB).astype(int), 0, NSUB - 1)
    reg = cid[:, None, None] * NSUB * NSUB + cid[None, :, None] * NSUB + cid[None, None, :]

    def b_masked(W):
        nbar = cnt[W > 0].mean()
        dW = np.where(W > 0, cnt / nbar - 1.0, 0.0)
        num = np.fft.irfftn(np.abs(np.fft.rfftn(dW)) ** 2, s=dW.shape, axes=(0, 1, 2))
        den = np.fft.irfftn(np.abs(np.fft.rfftn(W)) ** 2, s=W.shape, axes=(0, 1, 2))
        xi = binned(num, idx, nb) / np.maximum(binned(den, idx, nb), 1e-30)
        return np.sqrt(max(xi[use].sum() / xi_l[use].sum(), 0.0))
    full = b_masked(np.ones((n, n, n)))
    loo = np.array([b_masked((reg != k).astype(float)) for k in range(NSUB ** 3)])
    return full, loo


def jk_cov(v):
    m = v.mean(axis=0); return (len(v) - 1) / len(v) * (v - m).T @ (v - m)


def line(x, F, w):
    A = np.vstack([x, np.ones_like(x)]).T
    return np.linalg.solve(A.T @ (w[:, None] * A), A.T @ (w * F))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ngrid', type=int, default=256)
    ap.add_argument('--rmin', type=float, default=25.0); ap.add_argument('--rmax', type=float, default=60.0)
    ap.add_argument('--skip-F', action='store_true', help='only the b_eff jackknife (no CBL needed)')
    ap.add_argument('--samples', nargs='+', default=SAMPLES)
    ap.add_argument('--halo-dir', default='z0p00', help='subdirectory of data/halos with the halo positions')
    ap.add_argument('--out', default=None)
    ap.add_argument('--finder', default='bitvf', choices=['bitvf', 'revolver', 'versus_harmonised', 'vide'])
    ap.add_argument('--n-side', type=int, default=None,
                    help='JK regions per side (default: from the covariance file, n_jk = n_side^3; 4 -> 64, 5 -> 125)')
    ap.add_argument('--rmin-from-scan', default=None,
                    help='rmin_scan.json of scripts/rmin_scan_all.py: per-sample cuts and the list of PASS samples for --finder')
    ap.add_argument('--vsf-rmin', nargs='*', default=[], metavar='SAMPLE=R',
                    help='per-sample VSF cut overriding configs/run_config.json, e.g. 100P=21 75P=24 (needed for non-BitVF finders)')
    a = ap.parse_args()
    f = fiducial(); s8 = f['sigma8']
    lp = LinearPower(f['Omega_m'], f['Omega_b'], f['h'], f['n_s'], s8)
    edges = np.arange(10.0, 90.0 + 1e-9, 5.0); rc = 0.5 * (edges[1:] + edges[:-1])
    use = (rc >= a.rmin) & (rc <= a.rmax)
    tinker = json.load(open(os.path.join(ROOT, 'configs', 'aletheia_derived.json')))['b_eff']['tinker10']
    Ffull, Floo, xfull, xloo = [], [], [], []
    vsf_rmin = {k: float(v) for k, v in (kv.split('=') for kv in a.vsf_rmin)}
    samples = list(a.samples)
    if a.rmin_from_scan:                              # cuts selected by the chi2_red ~ 1 + stability rule (R10)
        sc = [r for r in json.load(open(a.rmin_from_scan)) if r['finder'] == a.finder and r['selected']]
        vsf_rmin.update({r['sample']: r['selected']['rmin'] for r in sc})
        samples = [s_ for s_ in samples if s_ in vsf_rmin]
    n_side = a.n_side
    if n_side is None:                                # from the covariance product of the first sample
        n_side = int(round(load_halo(samples[0], 'touch', vsf_rmin.get(samples[0]), a.finder).n_jk ** (1 / 3)))
    globals().update(SAMPLES=samples, HALO_DIR=a.halo_dir, FINDER=a.finder, NSUB=n_side, WSUB=BOX / n_side)
    print(f"finder = {a.finder}; VSF cuts: " + ', '.join(f"{s_}={vsf_rmin.get(s_, 'config')}" for s_ in SAMPLES)
          + f"; min voids per bin = {os.environ.get('VOID_MIN_COUNT', '20')}", flush=True)
    for s in SAMPLES:
        t0 = time.time()
        cache = os.path.join(ROOT, 'data', 'halos', 'beff_jk_cache', f'{a.halo_dir}_{s}_n{a.ngrid}_jk{NSUB ** 3}_r{a.rmin:g}-{a.rmax:g}.npz')
        if os.path.exists(cache):                     # b_eff resamples depend only on the haloes and the regions
            cz = np.load(cache); bf, bl = float(cz['full']), cz['loo']
        else:
            bf, bl = beff_loo(s, a.ngrid, lp, edges, use)
            os.makedirs(os.path.dirname(cache), exist_ok=True); np.savez(cache, full=bf, loo=bl)
        xfull.append(bf * s8); xloo.append(bl * s8)
        if not a.skip_F:
            dv = load_halo(s, 'touch', vsf_rmin.get(s), a.finder)
            from voidpipe.cosmology import halo_b_eff
            model = VdnModel(halo_b_eff(s), f)   # F = b_void exactly, whatever b_eff is passed (slope 1, offset b_void - b_eff)
            yfull, yloo = loo_vsf(s, dv)
            b0 = calib(dv, yfull, model, f, 1.60, half=0.80, step=0.005)   # 0.80-2.40, same as the R_min scan (--bgrid); 1.25-1.65 pinned B500_inf
            b0 = calib(dv, yfull, model, f, b0)
            Ffull.append(b0); Floo.append([calib(dv, yloo[k], model, f, b0, half=0.15) for k in range(NSUB ** 3)])
        print(f"{s}: b_eff(2PCF, {a.ngrid}^3) = {bf:.4f}, JK sigma = {np.sqrt(jk_cov(bl[:, None]))[0, 0]:.4f}"
              + ('' if a.skip_F else f"; F = {Ffull[-1]:.4f}, JK sigma = {np.sqrt(jk_cov(np.array(Floo[-1])[:, None]))[0, 0]:.4f}")
              + f"  [{time.time() - t0:.0f}s]")
    xloo = np.array(xloo).T; xfull = np.array(xfull)
    res = {'samples': SAMPLES, 'n_jk': NSUB ** 3, 'binning': os.environ.get('VOID_BINNING', 'standard'), 'ngrid': a.ngrid, 'fit_range_xi': [a.rmin, a.rmax], 'x_full': xfull.tolist(), 'x_loo': xloo.tolist(),
           'finder': a.finder, 'vsf_rmin': {s_: vsf_rmin.get(s_) for s_ in SAMPLES},
           'min_count': int(os.environ.get('VOID_MIN_COUNT', '20'))}
    Cx = jk_cov(xloo); rx = Cx / np.sqrt(np.outer(np.diag(Cx), np.diag(Cx)))
    print('\nx = b_eff sigma_8 (2PCF): JK sigma', np.round(np.sqrt(np.diag(Cx)), 4))
    print('correlation of x between samples:\n', np.round(rx, 3))
    if not a.skip_F:
        Floo = np.array(Floo).T; Ffull = np.array(Ffull)
        V = np.hstack([Floo, xloo]); CV = jk_cov(V); RV = CV / np.sqrt(np.outer(np.diag(CV), np.diag(CV)))
        print('\nF: JK sigma', np.round(np.sqrt(np.diag(CV)[:len(SAMPLES)]), 4))
        print('8x8 correlation (F_100P..F_30P, x_100P..x_30P):\n', np.round(RV, 2))
        n_s_ = len(SAMPLES)
        w = 1.0 / (np.diag(CV)[:n_s_] + 1.0 ** 2 * np.diag(CV)[n_s_:])     # weights only; errors come from the JK
        p_full = line(xfull, Ffull, w)
        P = np.array([line(xloo[k], Floo[k], w) for k in range(NSUB ** 3)]); CP = jk_cov(P)
        rho = CP[0, 1] / np.sqrt(CP[0, 0] * CP[1, 1]); x0 = -CP[0, 1] / CP[0, 0]
        def piv(x0_):
            v = CP[1, 1] + 2 * x0_ * CP[0, 1] + x0_ ** 2 * CP[0, 0]; c = CP[0, 1] + x0_ * CP[0, 0]
            return p_full[1] + p_full[0] * x0_, np.sqrt(v), c / np.sqrt(CP[0, 0] * v)
        print(f"\nline (full box): C_slope = {p_full[0]:.4f} +- {np.sqrt(CP[0,0]):.4f} (JK), C_offset = {p_full[1]:.4f} +- {np.sqrt(CP[1,1]):.4f} (JK), corr = {rho:.4f}")
        for lab, xx in (('decorrelating pivot', x0), ('pivot 0.87', 0.87)):
            cp, sp, rp = piv(xx)
            print(f"{lab}: x0 = {xx:.4f}, C_pivot = {cp:.4f} +- {sp:.4f}, corr(C_slope, C_pivot) = {rp:.3f}")
        res.update({'F_full': Ffull.tolist(), 'F_loo': Floo.tolist(), 'cov_Fx': CV.tolist(), 'corr_Fx': RV.tolist(),
                    'line_full': p_full.tolist(), 'cov_line_jk': CP.tolist(), 'pivot_decorrelating': float(x0)})
    fn = a.out or os.path.join(ROOT, 'data', 'halos', 'joint_jackknife_bias_z0.json')
    json.dump(res, open(fn, 'w'), indent=2); print('written', fn)


if __name__ == '__main__':
    main()
