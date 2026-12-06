#!/usr/bin/env python3
"""
plot_breakpoints_density.py (2026-11-21) — central test (D18): plot the breakpoints vs tracer density for all
finders in one figure and fit the trends to interpolate over the dilution fluctuations.
Per sample (100P nested dilutions, all dilution seeds) from the fixed-F R_min scans (data/density_central/scan_fixF*):
  p_best = max p-value over cuts with >= 6 bins (F fixed at its 100 % value)  -> the quantity behind pass/fail
  R_min  = selected cut (passes only)
Fit per finder: logistic P(pass) = 1 / (1 + exp(-(x - x50)/w)), x = log10 n, maximum likelihood on all samples
(dilution seeds included); n_fail = 10^x50 (50 % pass probability); 68 % interval from 1000 bootstrap resamples.
(A quadratic fit of log p was tried first and rejected: driven by the far low-density tail, it put BitVF's failure at
61 % although every BitVF sample passes down to 55 %.)
  python3 scripts/plot_breakpoints_density.py  -> plots/density_central/breakpoints_vs_density.png, data/density_central/breakpoints_fit.json
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dens_runs import assessments, bitvf_scans, SUF  # DENS_NREC50=1 -> BitVF Nrec 50
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
D = os.path.join(REPO, 'data', 'density_central')
N100 = 2.057556e-3                                   # 100P haloes per (h^-1 Mpc)^3
LAB = {'bitvf': 'BitVF', 'revolver': 'REVOLVER', 'versus_harmonised': 'VERSUS', 'vide': 'VIDE 2.0'}
if SUF: LAB['bitvf'] = 'BitVF Nrec 50'
COL = {'bitvf': 'C0', 'revolver': 'C1', 'versus_harmonised': 'C2', 'vide': 'C3'}
PMIN, NBMIN, PFLOOR = 0.05, 6, 1e-12


def frac(s):
    return 1.0 if s == '100P' else {'062': 0.0625}.get(s.split('_d')[1], int(s.split('_d')[1]) / 1000)   # d062 = 6.25 %


def load(fd):
    rows = {}
    for p in (fd == 'bitvf' and bitvf_scans()) or sorted(glob.glob(f'{D}/scan_fixF*_{fd}/rmin_scan.json')):
        if '4bins' in p or '_nu3_' in p:
            continue
        for r in json.load(open(p)):
            ok = [x['p'] for x in r['scan'] if x['p_bins'] >= NBMIN]
            rows[r['sample']] = dict(f=frac(r['sample']), seed='s20' in r['sample'],
                                     p=max(max(ok, default=0), PFLOOR), rmin=r['selected']['rmin'] if r['selected'] else None)
    return list(rows.values())


def fit(x, y):
    """Maximum-likelihood logistic fit of pass (y = 1) / fail (0) vs x; returns (x50, w)."""
    from scipy.optimize import minimize
    def nll(t):
        q = np.clip(1 / (1 + np.exp(-(x - t[0]) / np.exp(t[1]))), 1e-9, 1 - 1e-9)
        return -np.sum(y * np.log(q) + (1 - y) * np.log(1 - q))
    r = minimize(nll, [np.median(x), np.log(0.05)], method='Nelder-Mead', options={'xatol': 1e-5, 'fatol': 1e-8})
    return r.x[0], np.exp(r.x[1])


out, rng = {}, np.random.default_rng(42)
fig, (a0, a1, a2) = plt.subplots(1, 3, figsize=(18, 5.2), gridspec_kw={'wspace': 0.24})
xg = np.linspace(np.log10(0.05 * N100), np.log10(N100), 300)
for fd in LAB:
    R = load(fd); x = np.log10([r['f'] * N100 for r in R]); y = np.array([r['rmin'] is not None for r in R], float)
    x50, w = fit(x, y)
    bs = np.array([fit(x[i], y[i])[0] for i in (rng.integers(0, len(x), len(x)) for _ in range(1000))])
    lo, hi = np.percentile(bs, [16, 84])
    out[fd] = dict(n_samples=len(R), n_fail=10 ** x50, n_fail_68=[10 ** lo, 10 ** hi], f_fail=10 ** x50 / N100,
                   f_fail_68=[10 ** lo / N100, 10 ** hi / N100], mps_fail=10 ** (-x50 / 3), width_dex=w)
    lab = (f"{LAB[fd]}: n$_{{fail}}$ = {10 ** x50 * 1e3:.2f} [{10 ** lo * 1e3:.2f}, {10 ** hi * 1e3:.2f}]$\\times10^{{-3}}$"
           f" ({100 * 10 ** x50 / N100:.0f} %)")
    jit = (rng.random(len(y)) - 0.5) * 0.06
    a0.plot(10 ** x, y + jit, 'o', ms=4, color=COL[fd], ls='none', alpha=0.7)
    a0.plot(10 ** xg, 1 / (1 + np.exp(-(xg - x50) / w)), '-', color=COL[fd], lw=1.8, label=lab)
    a0.axvspan(10 ** lo, 10 ** hi, color=COL[fd], alpha=0.10)
    for seed, mk, ms in ((False, 'o', 6), (True, 's', 4)):
        m = np.array([r['seed'] == seed for r in R])
        a1.plot(10 ** x[m], [r['p'] for r, k in zip(R, m) if k], mk, ms=ms, color=COL[fd], ls='none', alpha=0.85 if not seed else 0.6,
                label=LAB[fd] if not seed else None)
    P = [r for r in R if r['rmin'] is not None]
    a2.plot([r['f'] * N100 for r in P], [r['rmin'] for r in P], 'o', ms=5, color=COL[fd], ls='none', label=LAB[fd])
a0.axhline(0.5, color='k', ls=':', lw=1)
a0.set_xscale('log'); a0.set_xlim(1e-4, 2.4e-3); a0.set_ylim(-0.1, 1.1)
a0.set_xlabel(r'tracer density $\bar n$ [$h^3\,{\rm Mpc}^{-3}$]'); a0.set_ylabel('passes the fixed-F scan (1) / fails (0)')
a0.set_title('(a) pass/fail per sample (jittered) and logistic fit;\nn$_{fail}$ = 50 % point, band = bootstrap 68 %', fontsize=8.5, loc='left')
a0.legend(fontsize=7.2, loc='upper left')
a1.axhline(PMIN, color='k', ls='--', lw=1); a1.text(1.1e-4, PMIN * 1.3, 'p = 0.05', fontsize=8)
a1.set_xscale('log'); a1.set_yscale('log'); a1.set_ylim(3e-13, 2); a1.set_xlim(1e-4, 2.4e-3)
a1.set_xlabel(r'tracer density $\bar n$ [$h^3\,{\rm Mpc}^{-3}$]'); a1.set_ylabel(r'best fixed-F p-value ($\geq 6$ bins)')
a1.set_title('(b) best fixed-F p-value with >= 6 bins (10$^{-12}$: no cut has 6 bins);\ncircles: dilution seed 2026, squares: seeds 2027–29', fontsize=8.5, loc='left')
a1.legend(fontsize=7.5, loc='lower right')
ng = np.logspace(-4, np.log10(2.4e-3), 200); rf = (3 / (4 * np.pi * 0.21 * ng)) ** (1 / 3)
a2.plot(ng, 2 * rf, 'k--', lw=1, label=r'2 R$_{\rm floor}$ (cleaning discreteness)')
a2.set_xscale('log'); a2.set_xlim(1e-4, 2.4e-3); a2.set_ylim(14, 32)
a2.set_xlabel(r'tracer density $\bar n$ [$h^3\,{\rm Mpc}^{-3}$]'); a2.set_ylabel(r'R$_{\rm min}$ [$h^{-1}$Mpc] (passing samples)')
a2.set_title('(c) selected R$_{min}$ vs density', fontsize=9, loc='left'); a2.legend(fontsize=8)
fig.suptitle('Central test: where each finder starts failing (100P nested dilutions, F fixed at 100 %, half-width bins, 125 JK); top axis: % of 100P', fontsize=10, y=1.06)
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter, NullLocator
TK = [1e-4, 2e-4, 5e-4, 1e-3, 2e-3]
for ax in (a0, a1, a2):                       # plain ticks in units of 1e-3 (default log labels overlapped)
    ax.xaxis.set_major_locator(FixedLocator(TK)); ax.xaxis.set_major_formatter(FixedFormatter(['0.1', '0.2', '0.5', '1', '2']))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r'tracer density $\bar n$ [$10^{-3}\,h^3\,{\rm Mpc}^{-3}$]')
    top = ax.secondary_xaxis('top', functions=(lambda n: n / N100 * 100, lambda q: q * N100 / 100))
    top.xaxis.set_major_locator(FixedLocator([5, 10, 25, 50, 100])); top.xaxis.set_major_formatter(FixedFormatter(['5', '10', '25', '50', '100 %']))
    top.xaxis.set_minor_locator(NullLocator()); top.tick_params(labelsize=7.5)
os.makedirs(os.path.join(REPO, 'plots', 'density_central'), exist_ok=True)
fn = os.path.join(REPO, 'plots', 'density_central', f'breakpoints_vs_density{SUF}.png'); fig.savefig(fn, dpi=150, bbox_inches='tight')
json.dump(out, open(os.path.join(D, f'breakpoints_fit{SUF}.json'), 'w'), indent=1)
print('written', fn)
for fd, o in out.items():
    print(f"{LAB[fd]:9s} f_fail {100 * o['f_fail']:.0f} % [{100 * o['f_fail_68'][0]:.0f}, {100 * o['f_fail_68'][1]:.0f}]  n_fail {o['n_fail'] * 1e3:.2f}e-3  MPS {o['mps_fail']:.1f}  width {o['width_dex']:.3f} dex  ({o['n_samples']} samples)")
