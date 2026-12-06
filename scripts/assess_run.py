#!/usr/bin/env python3
"""
assess_run.py  (MCMC engine v2, 2026-11-08)

Assess all seeds of one run:   python scripts/assess_run.py data/mcmc_v2/<run_stem>

Per seed: tau (emcee estimator), N/tau_max (>= 50 required), acceptance, medians and
68 % intervals. Across seeds: R-hat between INDEPENDENT seeds (< 1.01 required) and
agreement of the 68 % bounds (< 0.1 sigma required). On the pooled samples: credible
level at which the true cosmology sits in the joint (Omega_m, sigma8) posterior
(KDE highest-density level; 68 % means on the 68 % contour), figure of merit
1/sqrt(det C), the best-constrained combination sigma8 * Omega_m^alpha, prior-edge
pinning, and the best-fit chi2. Writes <run_stem>_assessment.json and appends one row
to data/mcmc_v2/registry.csv.
"""
import argparse
import csv
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from voidpipe.mcmc import load_chain, chi2_sf, REPO  # noqa: E402

NAMES = ['Omega_m', 'sigma8', 'b_void']


def _acf(x):
    n = len(x)
    f = np.fft.fft(x - x.mean(), n=2 * n)
    a = np.fft.ifft(f * np.conj(f))[:n].real
    return a / a[0] if a[0] > 0 else np.zeros(n)


def tau_emcee(y, c=5.0):
    """Integrated autocorrelation time, emcee/Goodman-Weare estimator (y: [nsteps, nwalkers])."""
    f = np.mean([_acf(y[:, k]) for k in range(y.shape[1])], axis=0)
    taus = 2.0 * np.cumsum(f) - 1.0
    m = np.arange(len(taus)) < c * taus
    w = int(np.argmin(m)) if np.any(~m) else len(taus) - 1
    return float(taus[w])


def kde_level(samples, point, nmax=5000, seed=0):
    """Fraction of posterior mass with density above the density at `point` (2D)."""
    rng = np.random.default_rng(seed)
    s = samples if len(samples) <= nmax else samples[rng.choice(len(samples), nmax, replace=False)]
    cov = np.cov(s.T) * len(s) ** (-1 / 3)           # Scott bandwidth in 2D
    inv = np.linalg.inv(cov)

    def dens(X):
        out = np.empty(len(X))
        for i in range(0, len(X), 500):
            d = X[i:i + 500, None, :] - s[None, :, :]
            out[i:i + 500] = np.exp(-0.5 * np.einsum('abi,ij,abj->ab', d, inv, d)).sum(1)
        return out
    return float(np.mean(dens(s) > dens(np.asarray(point)[None, :])[0]))


def best_combination(om, s8):
    """alpha minimising the scatter of ln(sigma8) + alpha ln(Omega_m)."""
    lo, ls = np.log(om), np.log(s8)
    alpha = -np.cov(lo, ls)[0, 1] / np.var(lo, ddof=1)
    comb = s8 * om ** alpha
    return float(alpha), float(np.std(comb)), float(np.median(comb))


def gelman_rubin(chains):
    """R-hat across independent runs; chains: list of 1D arrays (equal length after trimming)."""
    n = min(len(c) for c in chains)
    x = np.array([c[:n] for c in chains])
    m = x.shape[0]
    if m < 2:
        return None
    W = np.mean(np.var(x, axis=1, ddof=1))
    B = n * np.var(x.mean(axis=1), ddof=1)
    var = (n - 1) / n * W + B / n
    return float(np.sqrt(var / W))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('stem', help='path prefix: data/mcmc_v2/<run_stem>  (all *_seed*.json are used)')
    ap.add_argument('--min-n-over-tau', type=float, default=50.0)
    ap.add_argument('--plot', action='store_true', help='corner plot of the pooled samples (needs corner)')
    a = ap.parse_args()

    runs = sorted(glob.glob(a.stem + '_seed*.json'))
    if not runs:
        raise SystemExit(f'no runs match {a.stem}_seed*.json')
    pooled, per_seed, chi2s, meta = [], [], [], None
    for rp in runs:
        with open(rp) as f:
            meta = json.load(f)
        chain, logp, blobs = load_chain(os.path.join(os.path.dirname(rp), os.path.basename(meta['sampler']['storage'])))  # storage path may be the cluster's
        nsteps, nw, nd = chain.shape
        tau = np.array([tau_emcee(chain[:, :, j]) for j in range(nd)])
        burn = int(np.ceil(3 * tau.max()))
        thin = max(1, int(tau.min() / 2))
        post = chain[burn::thin].reshape(-1, nd)
        if blobs is not None:
            b = np.asarray(blobs)[burn::thin].reshape(-1)
            chi2s.append(np.nanmin(b) if np.any(np.isfinite(b)) else np.nan)
        q = np.percentile(post, [16, 50, 84], axis=0)
        per_seed.append({'run': os.path.basename(rp), 'nsteps': int(nsteps), 'tau': tau.round(2).tolist(),
                         'n_over_tau': float(nsteps / tau.max()), 'burn': burn, 'thin': thin,
                         'n_samples': int(len(post)), 'acceptance': meta['sampler'].get('acceptance'),
                         'converged_flag': meta['sampler'].get('converged'),
                         'q16': q[0].tolist(), 'q50': q[1].tolist(), 'q84': q[2].tolist()})
        pooled.append(post)

    allp = np.vstack(pooled)
    fid = meta['fiducial']
    truth = np.array([fid['Omega_m'], fid['sigma8']])
    sig = np.std(allp, axis=0)
    rhat = [gelman_rubin([p[:, j] for p in pooled]) for j in range(3)]
    if len(pooled) > 1:
        q16 = np.array([s['q16'] for s in per_seed]); q84 = np.array([s['q84'] for s in per_seed])
        bound_spread = float(np.max(np.concatenate([np.ptp(q16, axis=0), np.ptp(q84, axis=0)]) / np.tile(sig, 2)))
    else:
        bound_spread = None
    level = kde_level(allp[:, :2], truth)
    C = np.cov(allp[:, :2].T)
    alpha, s_comb, med_comb = best_combination(allp[:, 0], allp[:, 1])
    truth_comb = fid['sigma8'] * fid['Omega_m'] ** alpha
    bounds = np.array(meta['bounds'])
    span = bounds[:, 1] - bounds[:, 0]
    pin = {n: float(max(np.mean(allp[:, j] < bounds[j, 0] + 0.01 * span[j]),
                        np.mean(allp[:, j] > bounds[j, 1] - 0.01 * span[j]))) for j, n in enumerate(NAMES)}
    p = meta['p']
    chi2_min = float(np.nanmin(chi2s)) if chi2s else None
    nu = p - (2 if meta.get('bvoid_prior') else 3)
    ok_conv = all(s['n_over_tau'] >= a.min_n_over_tau for s in per_seed)
    ok_rhat = all(r is not None and r < 1.01 for r in rhat) if len(pooled) > 1 else None
    ok_bounds = (bound_spread < 0.1) if bound_spread is not None else None

    res = {
        'run_stem': meta['run_stem'], 'data': meta['data'], 'fiducial': fid['name'], 'n_seeds': len(runs),
        'convergence': {'all_seeds_n_over_tau_ge': a.min_n_over_tau, 'pass': ok_conv,
                        'rhat_between_seeds': rhat, 'rhat_pass': ok_rhat,
                        'max_68pc_bound_spread_in_sigma': bound_spread, 'bound_spread_pass': ok_bounds},
        'per_seed': per_seed,
        'pooled': {'median': np.median(allp, axis=0).tolist(),
                   'q16': np.percentile(allp, 16, axis=0).tolist(), 'q84': np.percentile(allp, 84, axis=0).tolist(),
                   'truth_credible_level_2d': level,
                   'fom_om_s8': float(1 / np.sqrt(np.linalg.det(C))),
                   'best_combination': {'alpha': alpha, 'sigma': s_comb, 'median': med_comb, 'truth': truth_comb,
                                        'pull': float((med_comb - truth_comb) / s_comb)},
                   'prior_edge_fraction': pin},
        'fit': {'chi2_min': chi2_min, 'nu': nu, 'p_value': chi2_sf(chi2_min, nu) if chi2_min is not None and nu > 0 else None},
        'calibration': meta['calibration'], 'bvoid_prior': meta['bvoid_prior'],
    }
    with open(a.stem + '_assessment.json', 'w') as f:
        json.dump(res, f, indent=2)

    print(f"{meta['run_stem']}  ({len(runs)} seeds, fiducial {fid['name']})")
    for s in per_seed:
        print(f"  {s['run']}: steps={s['nsteps']} tau={s['tau']} N/tau={s['n_over_tau']:.0f} acc={s['acceptance']:.2f}")
    print(f"  convergence: N/tau>={a.min_n_over_tau:g} {'PASS' if ok_conv else 'FAIL'} | R-hat(seeds)={np.round(rhat, 4).tolist() if rhat[0] else None} "
          f"{'' if ok_rhat is None else ('PASS' if ok_rhat else 'FAIL')} | 68% bound spread={bound_spread if bound_spread is None else round(bound_spread, 3)} sigma")
    for j, n in enumerate(NAMES):
        print(f"  {n:8s} = {res['pooled']['median'][j]:.4f}  [{res['pooled']['q16'][j]:.4f}, {res['pooled']['q84'][j]:.4f}]"
              f"   prior-edge fraction {pin[n]:.3f}")
    print(f"  truth ({truth[0]:.4f}, {truth[1]:.4f}) at the {100 * level:.0f}% credible level (2D); "
          f"FoM={res['pooled']['fom_om_s8']:.0f}; sigma8*Om^{alpha:.2f} = {med_comb:.4f} +/- {s_comb:.4f} "
          f"(truth {truth_comb:.4f}, pull {res['pooled']['best_combination']['pull']:+.2f})")
    if chi2_min is not None:
        p_val_str = f"(p = {res['fit']['p_value']:.3f})" if res['fit']['p_value'] is not None else "(p = N/A)"
        print(f"  best fit chi2 = {chi2_min:.2f} / nu={nu}  {p_val_str}")

    reg = os.path.join(REPO, 'data', 'mcmc_v2', 'registry.csv')
    row = {'run_stem': meta['run_stem'], 'data': meta['data'], 'fiducial': fid['name'], 'seeds': len(runs),
           'converged': ok_conv, 'rhat_max': max(r for r in rhat if r is not None) if rhat[0] else '',
           'bound_spread_sigma': bound_spread if bound_spread is not None else '',
           'Om': res['pooled']['median'][0], 'Om_lo': res['pooled']['q16'][0], 'Om_hi': res['pooled']['q84'][0],
           's8': res['pooled']['median'][1], 's8_lo': res['pooled']['q16'][1], 's8_hi': res['pooled']['q84'][1],
           'b_void': res['pooled']['median'][2], 'truth_level': level, 'fom': res['pooled']['fom_om_s8'],
           'alpha': alpha, 'comb_pull': res['pooled']['best_combination']['pull'],
           'cal_b_void': meta['calibration']['b_void'], 'cal_sigma': meta['calibration']['sigma'],
           'cal_chi2_red': meta['calibration']['chi2_red'], 'cal_p': meta['calibration']['p_value'],
           'chi2_min': chi2_min, 'nu': nu}
    new = not os.path.exists(reg)
    os.makedirs(os.path.dirname(reg), exist_ok=True)
    with open(reg, 'a', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(row))
        if new:
            w.writeheader()
        w.writerow(row)

    if a.plot:
        try:
            import corner
            import matplotlib; matplotlib.use('Agg')
        except ImportError:
            print('  (corner/matplotlib not installed: skipping the plot)')
            return
        fig = corner.corner(allp, labels=[r'$\Omega_m$', r'$\sigma_8$', r'$b_{\rm void}$'],
                            truths=[truth[0], truth[1], None], levels=(0.68, 0.95), smooth=1.0)
        fig.savefig(a.stem + '_corner.png', dpi=150, bbox_inches='tight')
        print(f'  corner plot: {a.stem}_corner.png')


if __name__ == '__main__':
    main()
