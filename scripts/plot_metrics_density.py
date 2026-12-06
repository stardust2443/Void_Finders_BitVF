#!/usr/bin/env python3
"""plot_metrics_density.py (2026-11-21) — D18 edit 7b: central-test contour metrics vs tracer density, all finders on one axis.
Points: dilution seed 2026; error bars where extra dilution seeds (2027-29) exist = std over all seeds at that density
(point then = seed mean). Panels: Omega_m and sigma_8 medians (68 % widths as bars), 2D truth credible level,
best-combination pull, best-combination precision.  -> plots/density_central/metrics_vs_density.png"""
import glob, json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dens_runs import assessments, bitvf_scans, SUF  # DENS_NREC50=1 -> BitVF Nrec 50
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
N100 = 2.057556e-3
LAB = {'bitvf': 'BitVF', 'revolver': 'REVOLVER', 'versus_harmonised': 'VERSUS', 'vide': 'VIDE 2.0'}
if SUF: LAB['bitvf'] = 'BitVF Nrec 50'
COL = {'bitvf': 'C0', 'revolver': 'C1', 'versus_harmonised': 'C2', 'vide': 'C3'}
OFF = {'bitvf': -0.009, 'revolver': -0.003, 'versus_harmonised': 0.003, 'vide': 0.009}   # dex offsets so bars don't overlap
TRUTH = (0.3186, 0.8278)
R = {}
for f in assessments():
    m = re.match(r'halo_(\w+?)_100P_(?:s(\d+)_)?(?:d(\d+)_)?touch', os.path.basename(f))
    p = json.load(open(f))['pooled']; b = p['best_combination']
    v = [p['median'][0], (p['q84'][0] - p['q16'][0]) / 2, p['median'][1], (p['q84'][1] - p['q16'][1]) / 2,
         p['truth_credible_level_2d'], b['pull'], 100 * b['sigma'] / b['median']]
    R.setdefault((m.group(1), int(m.group(3) or 1000)), []).append(v)
fig, ax = plt.subplots(5, 1, figsize=(7.5, 14), sharex=True, gridspec_kw={'hspace': 0.08})
YL = [r'$\Omega_m$', r'$\sigma_8$', '2D truth credible level', 'best-combination pull', 'best-combination precision [%]']
for (fd, d), vs in sorted(R.items()):
    vs = np.array(vs); x = d / 1000 * N100 * 10 ** OFF[fd]; first = (d == max(k[1] for k in R if k[0] == fd))
    mu, sd = vs.mean(0), (vs.std(0, ddof=1) if len(vs) > 1 else np.zeros(vs.shape[1]))
    mk = 's' if len(vs) > 1 else 'o'
    for i, (c, e) in enumerate([(0, 1), (2, 3)]):     # median with 68 % half-width (+ seed scatter in quadrature)
        ax[i].errorbar(x, mu[c], yerr=np.hypot(mu[e], sd[c]), fmt=mk, color=COL[fd], ms=5, capsize=2, label=LAB[fd] if first and i == 0 else None)
    for i, c in ((2, 4), (3, 5), (4, 6)):
        ax[i].errorbar(x, mu[c], yerr=sd[c] if len(vs) > 1 else None, fmt=mk, color=COL[fd], ms=5, capsize=2)
ax[0].axhline(TRUTH[0], color='k', ls='--', lw=1); ax[1].axhline(TRUTH[1], color='k', ls='--', lw=1)
ax[2].axhline(0.683, color='k', ls=':', lw=1); ax[2].axhline(0.954, color='k', ls='--', lw=1); ax[2].set_ylim(-0.02, 1.02)
for y, ls in ((0, '-'), (1, ':'), (-1, ':'), (2, '--'), (-2, '--')):
    ax[3].axhline(y, color='k', ls=ls, lw=0.8)
ax[3].fill_between([1e-4, 3e-3], -1, 1, color='0.85', zorder=0); ax[3].fill_between([1e-4, 3e-3], -2, 2, color='0.93', zorder=0)
for a, yl in zip(ax, YL):
    a.set_ylabel(yl)
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter, NullLocator
a = ax[-1]; a.set_xscale('log'); a.set_xlim(3e-4, 2.3e-3)
a.xaxis.set_major_locator(FixedLocator([5e-4, 1e-3, 2e-3])); a.xaxis.set_major_formatter(FixedFormatter(['0.5', '1', '2'])); a.xaxis.set_minor_formatter(NullFormatter())
a.set_xlabel(r'tracer density $\bar n$ [$10^{-3}\,h^3\,{\rm Mpc}^{-3}$]')
top = ax[0].secondary_xaxis('top', functions=(lambda n: n / N100 * 100, lambda q: q * N100 / 100))
top.xaxis.set_major_locator(FixedLocator([20, 30, 50, 75, 100])); top.xaxis.set_major_formatter(FixedFormatter(['20', '30', '50', '75', '100 %'])); top.xaxis.set_minor_locator(NullLocator())
ax[0].legend(fontsize=8, ncol=4, loc='upper left')
ax[0].set_title('Central test: contour metrics vs density (F fixed at 100 %). Circles: seed 2026; squares: mean of\n'
                'dilution seeds 2026-29, bars = seed std (in quadrature with 68 % width in top panels); points offset in x', fontsize=8.5, loc='left', pad=22)
fn = os.path.join(REPO, f'plots/density_central/metrics_vs_density{SUF}.png'); fig.savefig(fn, dpi=150, bbox_inches='tight'); print('written', fn)
