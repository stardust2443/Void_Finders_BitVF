#!/usr/bin/env python3
"""plot_dilution_vsf_pulls.py (2026-12-06) — R18 follow-up: where in R does the diluted BitVF Nrec 50 VSF depart from Vdn?
For every density (100 % anchor s42 + 90..50 %, 10 dilution seeds) and the R18 case-2 runs (F prior centred on the
per-density mean F, R_min 19.235): standardized pulls (d - m)/sigma_JK per bin against
  (a) Vdn at the true cosmology with F = prior centre (what the calibration assumes), and
  (b) Vdn at each run's posterior median (Omega_m, sigma_8, F) (what the MCMC settles on).
Small points = single seeds; large markers = mean over seeds (error = sd / sqrt(n)). Pulls of neighbouring bins are
correlated through the JK covariance, so the chi2 in each title uses the full covariance, not the sum of pulls^2.
  -> plots/density_central/dilution_vsf_pulls.png, data/density_central/dilution_vsf_pulls.json"""
import glob, json, os, re, sys
import numpy as np
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.path.insert(0, os.path.join(REPO, 'scripts'))
from voidpipe.mcmc import load_halo, VdnModel, chi2
from voidpipe.cosmology import fiducial
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

fid = fiducial(); T = (fid['Omega_m'], fid['sigma8'])
MC = os.path.join(REPO, 'data/mcmc_v2')
RM = os.environ.get('FDENS_RMIN', '19.2352'); SUF = '' if RM == '19.2352' else f'_R{RM[:2]}'   # FDENS_RMIN=21.6588 -> *_R21 outputs
runs = {}                                                     # density -> list of seed0 json paths
for f in glob.glob(f'{MC}/halo_bitvf_100P*_R{RM}_aletheia_gauss_dens_Fdens_n50t3_seed0.json') + \
         [f'{MC}/halo_bitvf_100P_touch_R{RM}_aletheia_gauss_dens_F100_n50t3_seed0.json']:
    m = re.search(r'_d(\d+)_touch', f); runs.setdefault(int(m.group(1)) / 10 if m else 100.0, []).append(f)

out, model_cache = {}, {}
dens_list = sorted(runs, reverse=True)
fig, axs = plt.subplots(3, 3, figsize=(15, 11), sharex=True, sharey=True)
for ax, d in zip(axs.flat, dens_list):
    P = {'truth': [], 'best': []}; c2 = {'truth': [], 'best': []}
    for f in sorted(runs[d]):
        meta = json.load(open(f)); lab = meta['meta']['sample']
        os.environ['VOID_BINNING'] = 'half_jk125_n50t3_' + ('s42' if lab == '100P' else lab)
        dv = load_halo(lab, 'touch', meta['meta']['rmin'], 'bitvf'); assert dv.label == meta['data']
        model = model_cache.setdefault(meta['b_eff'], VdnModel(meta['b_eff'], fid))
        med = json.load(open(f.replace('_seed0.json', '_assessment.json')))['pooled']['median']
        for k, th in (('truth', (T[0], T[1], meta['bvoid_prior'][0])), ('best', med)):
            m = model(*th, dv.r)
            P[k].append(dict(zip(np.round(dv.r, 2), (dv.y - m) / dv.sigma))); c2[k].append(chi2(dv, m))
    r = np.array(sorted({x for p in P['truth'] for x in p}))           # seeds may drop a sparse last bin: align on R
    o = {}
    for k, col, dx in (('truth', 'C0', -0.12), ('best', 'C3', 0.12)):
        A = np.array([[p.get(x, np.nan) for x in r] for p in P[k]]); nb = np.sum(np.isfinite(A), 0)
        mu = np.nanmean(A, 0); se = np.nanstd(A, 0, ddof=1) / np.sqrt(nb) if len(A) > 1 else 0 * mu
        ax.plot(np.repeat(r + dx, len(A)).reshape(len(r), -1).T, A, '.', color=col, ms=2.5, alpha=0.35)
        ax.errorbar(r + dx, mu, yerr=se, fmt='o' if k == 'truth' else 's', color=col, ms=6, capsize=2, ls='none',
                    label=('truth, F = density mean' if k == 'truth' else 'posterior median') + f': mean $\\chi^2$ {np.mean(c2[k]):.1f}')
        o[k] = dict(mean_pull=mu.tolist(), se=np.atleast_1d(se).tolist(), chi2_mean=float(np.mean(c2[k])), n=len(A))
    out[str(d)] = dict(r=r.tolist(), **o)
    ax.axhspan(-2, 2, color='0.93', zorder=0); ax.axhspan(-1, 1, color='0.85', zorder=0); ax.axhline(0, color='k', lw=0.8)
    ax.set_title(f'{d:g} % ({len(runs[d])} seed{"s" if len(runs[d]) > 1 else ""}), {len(r)} bins', fontsize=10)
    ax.legend(fontsize=7, loc='lower left'); ax.set_ylim(-4, 4)
for ax in axs[-1]: ax.set_xlabel(r'R [$h^{-1}$Mpc]')
for ax in axs[:, 0]: ax.set_ylabel(r'(d$-$m)/$\sigma_{JK}$')
fig.suptitle(rf'BitVF Nrec 50 diluted VSF vs Vdn, $R_{{\min}}$={float(RM):.1f}: pulls at the truth (F = per-density mean) and at each run’s posterior median', fontsize=11)
fig.tight_layout()
fn = os.path.join(REPO, f'plots/density_central/dilution_vsf_pulls{SUF}.png'); fig.savefig(fn, dpi=140)
json.dump(out, open(os.path.join(REPO, f'data/density_central/dilution_vsf_pulls{SUF}.json'), 'w'), indent=1)
print('R bins:', ' '.join(f'{x:5.1f}' for x in out['100.0']['r']))
for d in dens_list:
    o = out[str(d)]
    print(f"{d:5g} truth " + ' '.join(f'{x:+5.2f}' for x in o['truth']['mean_pull']) + f"  chi2 {o['truth']['chi2_mean']:.1f}")
    print(f"{'':5s} best  " + ' '.join(f'{x:+5.2f}' for x in o['best']['mean_pull']) + f"  chi2 {o['best']['chi2_mean']:.1f}")
print('wrote', fn)
