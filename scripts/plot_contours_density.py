#!/usr/bin/env python3
"""
plot_contours_density.py  (2026-11-20) — central test (D18): Omega_m - sigma_8 68/95 % contours vs tracer density,
F fixed at the 100 % calibration (runs *_dens_fixF, configs/runs_density_central*.txt). Discovers every assessed run,
seed-2026 dilutions only (dilution seeds 2027-29 give the scatter, not extra contours).
  python3 scripts/plot_contours_density.py
  -> plots/density_central/contours_by_finder.png   one panel per finder, densities overlaid (dark = dense)
     plots/density_central/contours_by_density.png  one panel per density, finders overlaid
Contours: Gaussian KDE on up to 6000 pooled post-burn samples (burn/thin from the assessment), levels enclosing 68/95 %.
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dens_runs import assessments, bitvf_scans, SUF  # DENS_NREC50=1 -> BitVF Nrec 50
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..')); sys.path.insert(0, HERE)
from voidpipe.mcmc import load_chain
TRUTH = (0.3186, 0.8278)
LAB = {'bitvf': 'BitVF', 'revolver': 'REVOLVER', 'versus_harmonised': 'VERSUS', 'vide': 'VIDE 2.0'}
if SUF: LAB['bitvf'] = 'BitVF Nrec 50'
FCOL = {'bitvf': 'C0', 'revolver': 'C1', 'versus_harmonised': 'C2', 'vide': 'C3'}


def samples(stem, a):
    out = []
    for ps in a['per_seed']:
        m = json.load(open(os.path.join(os.path.dirname(stem), ps['run']))); st = m['sampler']['storage']
        if not os.path.exists(st):
            st = os.path.join(REPO, st.split('/void_analysis/', 1)[1])
        ch, _, _ = load_chain(st)
        out.append(ch[ps['burn']::ps['thin']].reshape(-1, ch.shape[-1])[:, :2])
    return np.vstack(out)


def contour(ax, xy, color, lws=(1.0, 1.8), ls='-'):
    s = xy[np.random.default_rng(1).choice(len(xy), min(6000, len(xy)), replace=False)]
    k = gaussian_kde(s.T)
    x = np.linspace(0.10, 0.60, 160); y = np.linspace(0.65, 1.05, 160); X, Y = np.meshgrid(x, y)
    Z = k(np.vstack([X.ravel(), Y.ravel()])).reshape(X.shape)
    zs = np.sort(Z.ravel())[::-1]; cs = np.cumsum(zs) / zs.sum()
    ax.contour(X, Y, Z, levels=[zs[np.searchsorted(cs, q)] for q in (0.95, 0.68)], colors=[color], linestyles=[ls], linewidths=list(lws))


def frac(sample):
    return 1.0 if sample == '100P' else int(sample.split('_d')[1]) / 1000


runs = {}
for fn in sorted(assessments()):
    name = os.path.basename(fn)[5:]
    fd = next(k for k in LAB if name.startswith(k + '_'))
    s = name[len(fd) + 1:].split('_touch')[0]
    if '_s20' in s:
        continue
    a = json.load(open(fn)); runs[(fd, frac(s))] = dict(stem=fn.replace('_assessment.json', ''), a=a)
assert runs, 'no *_dens_fixF assessments found'
cache = {k: samples(v['stem'], v['a']) for k, v in runs.items()}
out = os.path.join(REPO, 'plots', 'density_central'); os.makedirs(out, exist_ok=True)
fracs = sorted({f for _, f in runs}, reverse=True)
cmap = plt.get_cmap('viridis'); fcol = {f: cmap(0.85 * i / max(1, len(fracs) - 1)) for i, f in enumerate(fracs)}
note = ('F prior and b$_{eff}$ of 100P at every density; 68 % (thick) / 95 % (thin); '
        '100 % = calibration anchor (circular by construction); one dilution realisation per density')


def finish(fig, axs, title, fn):
    for ax in axs.ravel():
        ax.plot(*TRUTH, marker='*', ms=13, color='k', ls='none')
        ax.set_xlim(0.06, 0.62); ax.set_ylim(0.66, 1.02)
    for ax in axs[-1] if axs.ndim > 1 else axs: ax.set_xlabel(r'$\Omega_{\rm m}$')
    for ax in (axs[:, 0] if axs.ndim > 1 else axs[:1]): ax.set_ylabel(r'$\sigma_8$')
    fig.suptitle(title + '\n' + note, fontsize=9.5)
    fn = fn.replace('.png', SUF + '.png'); fig.savefig(os.path.join(out, fn), dpi=150, bbox_inches='tight'); print('written', os.path.join(out, fn))


# 1. one panel per finder, densities overlaid
fig, axs = plt.subplots(2, 2, figsize=(11, 10), sharex=True, sharey=True, gridspec_kw={'hspace': 0.12, 'wspace': 0.06})
for ax, fd in zip(axs.ravel(), LAB):
    hs = []
    for f in fracs:
        if (fd, f) in runs:
            contour(ax, cache[(fd, f)], fcol[f])
            tl = runs[(fd, f)]['a']['pooled']['truth_credible_level_2d']
            hs.append(Line2D([], [], color=fcol[f], lw=1.8, label=f'{100 * f:g} %  [truth at {100 * tl:.0f} %]'))
    hs.append(Line2D([], [], marker='*', ms=11, color='k', ls='none', label='Aletheia truth'))
    ax.set_title(f'{LAB[fd]}', fontsize=10, loc='left'); ax.legend(handles=hs, fontsize=7.5, loc='upper left', framealpha=0.9)
finish(fig, axs, 'Central test: Ω$_m$–σ$_8$ vs tracer density (100P nested dilutions), per finder', 'contours_by_finder1.png')

# 2. one panel per density (where at least one finder passes), finders overlaid
nd = len(fracs); ncol = min(3, nd); nrow = int(np.ceil(nd / ncol))
fig, axs = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 4.2 * nrow), sharex=True, sharey=True, squeeze=False,
                        gridspec_kw={'hspace': 0.15, 'wspace': 0.06})
for ax, f in zip(axs.ravel(), fracs):
    hs = []
    for fd in LAB:
        if (fd, f) in runs:
            contour(ax, cache[(fd, f)], FCOL[fd])
            tl = runs[(fd, f)]['a']['pooled']['truth_credible_level_2d']
            hs.append(Line2D([], [], color=FCOL[fd], lw=1.8, label=f'{LAB[fd]}  [truth at {100 * tl:.0f} %]'))
    ax.set_title(f'{100 * f:g} % of 100P', fontsize=10, loc='left'); ax.legend(handles=hs, fontsize=7.5, loc='upper left', framealpha=0.9)
for ax in axs.ravel()[nd:]: ax.set_visible(False)
finish(fig, axs, 'Central test: Ω$_m$–σ$_8$ per density, finders compared (missing finder = fails the fixed-F R$_{min}$ scan)',
       'contours_by_density.png')
