#!/usr/bin/env python3
"""
plot_F_lines_finders.py  (2026-11-18)
F = C_slope x + C_offset (x = b_eff sigma_8 from the 2PCF) for several finders on one figure, from the outputs of
joint_jackknife_bias.py (one json per finder). Points: F and x with jackknife errors (no connecting lines); lines:
best fit with the 68 % band from the JK covariance of (C_slope, C_offset); lower panel: (F - line)/sigma_F.
  python scripts/plot_F_lines_finders.py data/halos/jjb_half_*.json
Output: plots/finder_comparison/F_vs_beffs8_finders_<binning>.png
"""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
LABEL = {'bitvf': 'BitVF', 'revolver': 'REVOLVER', 'versus_harmonised': 'VERSUS', 'vide': 'VIDE 2.0'}
files = sys.argv[1:]
fig, (ax, axp) = plt.subplots(2, 1, figsize=(7.2, 7.4), sharex=True, gridspec_kw={'height_ratios': [3, 1], 'hspace': 0.06})
binning = 'standard'
for i, fn in enumerate(files):
    d = json.load(open(fn)); binning = d.get('binning', binning)
    if 'F_full' not in d:
        continue
    n = len(d['samples']); C = np.array(d['cov_Fx'])
    F, x = np.array(d['F_full']), np.array(d['x_full']); sF, sx = np.sqrt(np.diag(C)[:n]), np.sqrt(np.diag(C)[n:])
    p, CP = np.array(d['line_full']), np.array(d['cov_line_jk'])
    c = f'C{i}'; sgn = '+' if p[1] >= 0 else '−'
    kind = 'mass bins' if d['samples'][0].startswith('B') else 'cumulative'
    lab = (f"{LABEL.get(d['finder'], d['finder'])}, {kind} ({n}): F = ({p[0]:.3f} ± {np.sqrt(CP[0,0]):.3f}) x "
           f"{sgn} ({abs(p[1]):.3f} ± {np.sqrt(CP[1,1]):.3f})")
    ax.errorbar(x, F, xerr=sx, yerr=sF, fmt='o', ms=5, color=c, ls='none', label=lab)
    for xi, Fi, s in zip(x, F, d['samples']):
        if i == 0 or kind == 'mass bins':                # sample names once per x set, below the axis (x is the same for every finder)
            ax.annotate(s, (xi, Fi), textcoords='offset points', xytext=(7, -13) if kind == 'cumulative' else (-7, 7),
                        ha='left' if kind == 'cumulative' else 'right', fontsize=7.5, color=c)
    xx = np.linspace(min(x) - 0.03, max(x) + 0.03, 100)
    band = np.sqrt(CP[0, 0] * xx ** 2 + 2 * CP[0, 1] * xx + CP[1, 1])
    ax.plot(xx, p[0] * xx + p[1], color=c, lw=1.4); ax.fill_between(xx, p[0] * xx + p[1] - band, p[0] * xx + p[1] + band, color=c, alpha=0.15)
    axp.plot(x, (F - (p[0] * x + p[1])) / sF, 'o', color=c, ls='none')
axp.axhspan(-2, 2, color='0.92'); axp.axhspan(-1, 1, color='0.82'); axp.axhline(0, color='k', lw=0.8)
ax.set_ylabel('F (calibrated b_void)'); axp.set_ylabel(r'$(F-{\rm line})/\sigma_F$'); axp.set_xlabel(r'$x = b_{\rm eff}\,\sigma_8$ (2PCF)')
fig.legend(loc='lower center', ncol=1, fontsize=8.5, frameon=False, bbox_to_anchor=(0.5, -0.11))
ax.set_title(f'F(b_eff σ8) per finder, same cleaning, bins {binning}', fontsize=10)
out = os.path.join(HERE, '..', 'plots', 'finder_comparison'); os.makedirs(out, exist_ok=True)
fn = os.path.join(out, f'F_vs_beffs8_finders_{binning}.png'); fig.savefig(fn, dpi=150, bbox_inches='tight'); print('written', fn)
