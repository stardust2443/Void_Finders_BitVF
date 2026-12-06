#!/usr/bin/env python3
"""
plot_contours_finders.py  (2026-11-19)
Omega_m - sigma_8 68/95 % contours of the half-bin contour runs (configs/runs_contours_half.txt), pooled over seeds,
in four panels: (a) all finders at 100P, (b) BitVF cumulative samples, (c) BitVF mass bins, (d) REVOLVER and VERSUS
samples. Truth (Aletheia: Omega_m 0.3186, sigma_8 0.8278) marked. Runs with an F prior calibrated on the same sample
(VERSUS, VIDE: no held-out line possible) are dashed and labelled "cal. prior".
Contours: Gaussian KDE on up to 6000 pooled samples, levels enclosing 68 and 95 % of the KDE mass.
  python3 scripts/plot_contours_finders.py          -> plots/finder_comparison/contours_om_s8_half_jk125.png
"""
import glob, json, os, re, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..')); sys.path.insert(0, HERE)
from voidpipe.mcmc import load_chain
TRUTH = (0.3186, 0.8278)
LAB = {'bitvf': 'BitVF', 'revolver': 'REVOLVER', 'versus_harmonised': 'VERSUS', 'vide': 'VIDE 2.0'}


def samples(stem):
    out = []
    for fn in sorted(glob.glob(stem + '_seed*.json')):
        m = json.load(open(fn)); st = m['sampler']['storage']
        if not os.path.exists(st):                                   # chains written on the Mac, read elsewhere
            st = os.path.join(REPO, st.split('/void_analysis/', 1)[1])
        ch, lp, _ = load_chain(st)
        a = json.load(open(stem + '_assessment.json'))
        ps = [p for p in a['per_seed'] if p['run'] == os.path.basename(fn)][0]
        out.append(ch[ps['burn']::ps['thin']].reshape(-1, ch.shape[-1]))
    return np.vstack(out)


def contour(ax, xy, color, ls, label):
    rng = np.random.default_rng(1)
    s = xy[rng.choice(len(xy), min(6000, len(xy)), replace=False)]
    k = gaussian_kde(s.T)
    x = np.linspace(0.10, 0.60, 160); y = np.linspace(0.65, 1.05, 160); X, Y = np.meshgrid(x, y)
    Z = k(np.vstack([X.ravel(), Y.ravel()])).reshape(X.shape)
    zs = np.sort(Z.ravel())[::-1]; cs = np.cumsum(zs) / zs.sum()
    lv = [zs[np.searchsorted(cs, q)] for q in (0.95, 0.68)]
    ax.contour(X, Y, Z, levels=lv, colors=[color], linestyles=[ls], linewidths=[1.0, 1.8])
    return Line2D([], [], color=color, ls=ls, lw=1.8, label=label)


runs = {}
for fn in sorted(glob.glob(os.path.join(REPO, 'data', 'mcmc_v2', '*_half_assessment.json'))):
    stem = fn.replace('_assessment.json', ''); a = json.load(open(fn))
    m = re.match(r'halo_(.+)_(\w+?)_touch_R[\d.]+_aletheia_(\w+)_half', os.path.basename(stem))
    fd, s = m.group(1).rsplit('_', 1) if False else (None, None)
    name = os.path.basename(stem)[5:]
    fd = next(k for k in LAB if name.startswith(k + '_'))
    s = name[len(fd) + 1:].split('_touch')[0]
    runs[(fd, s)] = dict(stem=stem, cal='_cal_' in name, tl=a['pooled']['truth_credible_level_2d'])
panels = [('(a) 100P, all finders', [(f, '100P') for f in LAB]),
          ('(b) BitVF, cumulative samples', [('bitvf', s) for s in ('100P', '75P', '50P', '30P')]),
          ('(c) BitVF, mass bins', [('bitvf', s) for s in ('B100_200', 'B200_500', 'B500_inf')]),
          ('(d) REVOLVER and VERSUS', [('revolver', s) for s in ('100P', '75P', '50P')] + [('versus_harmonised', s) for s in ('100P', '75P')])]
fig, axs = plt.subplots(2, 2, figsize=(11, 10), sharex=True, sharey=True, gridspec_kw={'hspace': 0.12, 'wspace': 0.06})
cache = {}
for ax, (title, keys) in zip(axs.ravel(), panels):
    hs = []
    for i, key in enumerate([k for k in keys if k in runs]):
        r = runs[key]
        if key not in cache:
            cache[key] = samples(r['stem'])[:, :2]
        c = f'C{i}'; ls = '--' if r['cal'] else '-'
        hs.append(contour(ax, cache[key], c, ls, f"{LAB[key[0]]} {key[1]}{' (cal. prior)' if r['cal'] else ''}  [truth at {100 * r['tl']:.0f} %]"))
    ax.plot(*TRUTH, marker='*', ms=13, color='k', ls='none'); hs.append(Line2D([], [], marker='*', ms=11, color='k', ls='none', label='Aletheia truth'))
    ax.set_title(title, fontsize=10, loc='left'); ax.legend(handles=hs, fontsize=7.5, loc='upper left', frameon=True, framealpha=0.9)
    ax.set_xlim(0.15, 0.60); ax.set_ylim(0.72, 1.02)
for ax in axs[1]: ax.set_xlabel(r'$\Omega_{\rm m}$')
for ax in axs[:, 0]: ax.set_ylabel(r'$\sigma_8$')
fig.suptitle('VSF cosmology, same cleaning for all finders, half-width bins (125 JK); 68 % (thick) and 95 % (thin) contours\n'
             'F prior: held out from the other samples of the same finder; dashed = F calibrated on the same sample (circular)', fontsize=10)
out = os.path.join(REPO, 'plots', 'finder_comparison'); os.makedirs(out, exist_ok=True)
fn = os.path.join(out, 'contours_om_s8_half_jk125.png'); fig.savefig(fn, dpi=150, bbox_inches='tight'); print('written', fn)
