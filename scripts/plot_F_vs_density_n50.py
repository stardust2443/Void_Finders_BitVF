#!/usr/bin/env python3
"""plot_F_vs_density_n50.py (2026-11-28, decision D21): F vs halo density, BitVF Nrec 50 only, dilution scatter only.
All dilution catalogues use reconstruction seed 42, so 100 % = seed 42 alone (no error bar: no dilution scatter there).
Other densities: 10 nested dilution seeds (base + 2027-35). Reconstruction scatter (seeds 42-51 at 100 %) is printed separately.
Significance of the rise: per dilution seed, least-squares slope of F vs density (100 % point shared), then t = mean / (sd/sqrt(n));
also F(d) - F(100) in units of the dilution sd and of sd/sqrt(n).
Reads data/density_central/F_vs_density_nrec.json (run plot_F_vs_density_nrec.py first).
  -> plots/density_central/F_vs_density_n50.png, data/density_central/F_vs_density_n50_significance.json"""
import json, os, re
import numpy as np
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
rows = json.load(open(os.path.join(REPO, 'data/density_central/F_vs_density_nrec.json')))['nrec50']
RMINS = sorted({r['rmin'] for r in rows})


def dseed(r):                                              # dilution seed id ('base' = make_halo_dilutions default)
    m = re.search(r'_s(\d{4})_', r['sample']); return m.group(1) if m else 'base'


res = {}
fig, axs = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
for ax, rmin in zip(axs, RMINS):
    R = [r for r in rows if r['rmin'] == rmin]
    rec = np.array([r['F'] for r in R if r['density'] == 100])             # reconstruction seeds 42-51
    F100 = next(r['F'] for r in R if r['label'] == 's42')
    D = [r for r in R if r['density'] < 100]
    dens = sorted({r['density'] for r in D}, reverse=True)
    seeds = sorted({dseed(r) for r in D})
    Fm = {(dseed(r), r['density']): r['F'] for r in D}
    assert all((s, d) in Fm for s in seeds for d in dens), 'missing (seed, density) pair'
    x = np.array([100.0] + dens)
    slopes = np.array([np.polyfit(x, [F100] + [Fm[(s, d)] for d in dens], 1)[0] for s in seeds]) * -10   # per 10 % dilution
    t = slopes.mean() / (slopes.std(ddof=1) / np.sqrt(len(slopes)))
    per_d = []
    for d in dens:
        v = np.array([Fm[(s, d)] for s in seeds]); dF = v.mean() - F100
        per_d.append(dict(density=d, n=len(v), mean=v.mean(), sd=v.std(ddof=1), dF=dF,
                          dF_over_sd=dF / v.std(ddof=1), dF_over_sem=dF / (v.std(ddof=1) / np.sqrt(len(v)))))
        ax.errorbar(np.full(len(v), d) + 0.6, v, fmt='s', ms=3, color='C3', alpha=0.35, mfc='none')
        ax.errorbar(d, v.mean(), v.std(ddof=1) / np.sqrt(len(v)), fmt='s', ms=8, color='C3', mec='k', capsize=3,
                    label='mean of 10 dilution seeds (error = sd/√10)' if d == dens[0] else None)
    ax.plot(100, F100, 's', ms=9, color='C3', mfc='white', mec='k', label='100 % (reconstruction seed 42, no dilution)')
    ax.plot([], [], 's', ms=3, color='C3', alpha=0.35, mfc='none', label='single dilution seed')
    ax.set_title(f'R_min = {rmin:.1f} h$^{{-1}}$Mpc: dF per 10 % dilution = {slopes.mean():.4f} ± '
                 f'{slopes.std(ddof=1) / np.sqrt(len(slopes)):.4f} ({t:.0f}σ)', fontsize=9)
    ax.set_xlabel('halo density (% of 100P)'); ax.invert_xaxis(); ax.grid(alpha=0.3)
    res[str(rmin)] = dict(F100_s42=F100, recon_sd=rec.std(ddof=1), recon_n=len(rec), slope_per10=slopes.mean(),
                          slope_sem=slopes.std(ddof=1) / np.sqrt(len(slopes)), slope_sd=slopes.std(ddof=1), t=t,
                          p_two_sided=2 * stats.t.sf(abs(t), len(slopes) - 1), seeds_rising=int((slopes > 0).sum()), per_density=per_d)
axs[0].set_ylabel('F (free fit at the fiducial cosmology)'); axs[0].legend(fontsize=7, loc='upper left')
fig.suptitle('BitVF Nrec 50: calibration F vs halo density, dilution scatter only (reconstruction seed 42 throughout)', fontsize=10)
fig.tight_layout()
fig.savefig(os.path.join(REPO, 'plots/density_central/F_vs_density_n50.png'), dpi=150)
json.dump(res, open(os.path.join(REPO, 'data/density_central/F_vs_density_n50_significance.json'), 'w'), indent=1)

for rmin, r in res.items():
    print(f"\nR_min {float(rmin):.1f}: F(100 %, s42) = {r['F100_s42']:.4f}; reconstruction sd (seeds 42-51) = {r['recon_sd']:.4f}")
    print(f"  slope per 10 % dilution {r['slope_per10']:+.4f} ± {r['slope_sem']:.4f} (seed sd {r['slope_sd']:.4f}), "
          f"t = {r['t']:.1f}, p = {r['p_two_sided']:.1e}, rising in {r['seeds_rising']}/10 seeds")
    print('  dens  mean F   sd(dil)  F-F100  /sd   /(sd/√n)')
    for q in r['per_density']:
        print(f"  {q['density']:4.0f}  {q['mean']:.4f}  {q['sd']:.4f}  {q['dF']:+.4f}  {q['dF_over_sd']:5.1f}  {q['dF_over_sem']:6.1f}")
