#!/usr/bin/env python3
"""plot_Fdens_test.py (2026-12-05) — result R18 (fixed vs per-density F): Omega_m, sigma_8 vs tracer density for BitVF Nrec 50, with
case 1 = F fixed at the 100 % calibration (tag _dens_F100_n50t3) and case 2 = F = mean over the 10 dilution seeds at that
density (_dens_Fdens_n50t3); R_min 19.235 everywhere. Points = pooled posterior median +- 68 % per dilution seed;
open markers = seeds whose calibration fit at R_min has p < 0.05 (data/density_central/Fdens_test_calibration_R19.json).
  -> plots/density_central/Fdens_test.png, data/density_central/Fdens_test_summary.json (+ table on stdout)"""
import glob, json, os, re
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
TRUTH = (0.3186, 0.8278)
RM = os.environ.get('FDENS_RMIN', '19.2352'); SUF = '' if RM == '19.2352' else f'_R{RM[:2]}'   # FDENS_RMIN=21.6588 -> *_R21 outputs
CASES = {'F100': ('F fixed at 100 % calibration', 'C0', -0.9), 'Fdens': ('F calibrated at each density', 'C3', 0.9)}
cal = json.load(open(os.path.join(REPO, f'data/density_central/Fdens_test_calibration_R{RM[:2]}.json')))

rows = []
for f in glob.glob(os.path.join(REPO, 'data/mcmc_v2/halo_bitvf_100P*_dens_F*_n50t3_assessment.json')):
    m = re.match(r'halo_bitvf_(100P(?:_s(\d+))?(?:_d(\d+))?)_touch_R' + re.escape(RM) + r'_aletheia_gauss_dens_(F100|Fdens)_n50t3_', os.path.basename(f))
    if not m:
        continue
    a = json.load(open(f)); p = a['pooled']
    lab, dens = m.group(1), int(m.group(3) or 1000) / 10
    rows.append(dict(label=lab, dens=dens, seed=int(m.group(2) or 2026), case=m.group(4),
                     med=p['median'][:2], lo=p['q16'][:2], hi=p['q84'][:2], F=p['median'][2],
                     level=p['truth_credible_level_2d'], conv=bool(a['convergence']['pass']),
                     cal_p=cal['p_at_rmin'].get(lab, np.nan)))
assert rows, 'no assessments found'

fig, axs = plt.subplots(3, 1, figsize=(9, 10), sharex=True)
for case, (name, col, dx) in CASES.items():
    R = [r for r in rows if r['case'] == case or r['dens'] == 100]
    for r in R:
        x = r['dens'] + dx * (0.25 + 0.05 * (r['seed'] - 2026))       # spread the 10 seeds inside each density
        mfc = 'none' if r['cal_p'] < 0.05 else col
        for k in range(2):
            axs[k].errorbar(x, r['med'][k], yerr=[[r['med'][k] - r['lo'][k]], [r['hi'][k] - r['med'][k]]],
                            fmt='o', ms=3.5, mfc=mfc, color=col, lw=0.8)
        axs[2].plot(x, r['level'], 'o', ms=3.5, mfc=mfc, color=col)
    axs[0].plot([], [], 'o', color=col, label=name)
axs[0].plot([], [], 'o', mfc='none', color='k', label='calibration p < 0.05 at R_min')
for k, t in enumerate(TRUTH):
    axs[k].axhline(t, color='k', ls='--', lw=0.8)
for lv in (0.68, 0.95):
    axs[2].axhline(lv, color='grey', ls=':', lw=0.8)
axs[0].set_ylabel(r'$\Omega_m$'); axs[1].set_ylabel(r'$\sigma_8$'); axs[2].set_ylabel('truth 2D credible level')
axs[2].set_xlabel('halo density [% of 100P]'); axs[0].legend(fontsize=8)
axs[0].set_title(rf'BitVF Nrec 50, $R_{{\min}}={float(RM):.1f}\,h^{{-1}}$Mpc: posterior median $\pm$68 % per dilution seed')
fig.tight_layout()
out = os.path.join(REPO, f'plots/density_central/Fdens_test{SUF}.png'); fig.savefig(out, dpi=150)

summ = {}
print(f"{'dens':>5} {'case':>6} {'n':>3} {'Om mean':>8} {'(Om-t)/s':>9} {'in68':>5} {'in95':>5} {'F':>6} {'conv':>5}")
for d in sorted({r['dens'] for r in rows}, reverse=True):
    for case in CASES:
        R = [r for r in rows if r['dens'] == d and r['case'] == case]
        if not R:
            continue
        sig = [(r['hi'][0] - r['lo'][0]) / 2 for r in R]
        pull = np.mean([(r['med'][0] - TRUTH[0]) / s for r, s in zip(R, sig)])
        s = dict(n=len(R), Om_mean=float(np.mean([r['med'][0] for r in R])), Om_pull_mean=float(pull),
                 truth_in68=sum(r['level'] <= 0.68 for r in R), truth_in95=sum(r['level'] <= 0.95 for r in R),
                 F_post=float(np.mean([r['F'] for r in R])), converged=sum(r['conv'] for r in R),
                 n_cal_p_lt_005=sum(r['cal_p'] < 0.05 for r in R))
        summ[f'{d:g}_{case}'] = s
        print(f"{d:5.0f} {case:>6} {s['n']:3d} {s['Om_mean']:8.3f} {pull:+9.2f} {s['truth_in68']:5d} {s['truth_in95']:5d} "
              f"{s['F_post']:6.3f} {s['converged']:5d}")
json.dump(dict(rows=rows, summary=summ), open(os.path.join(REPO, f'data/density_central/Fdens_test_summary{SUF}.json'), 'w'), indent=1)
print('wrote', out)
