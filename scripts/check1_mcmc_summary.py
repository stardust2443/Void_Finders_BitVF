#!/usr/bin/env python3
"""check1_mcmc_summary.py (2026-11-23): tabulate the check-1 MCMC assessments.

  1B: python3 scripts/check1_mcmc_summary.py 1B   (_dens_ownF; compared with check1B_cosmo_owncalib.json MAPs)
  N50: python3 scripts/check1_mcmc_summary.py N50 (BitVF Nrec 50 seeds 42-51 + shifts, _dens_ownF_n50t3_<L>; vs 1B shifts of the other finders)
  A50: python3 scripts/check1_mcmc_summary.py A50 (BitVF Nrec 50 1A, _dens_fixF_n50t3 -> bitvf_n50t3_1A_mcmc.*)
  1A: python3 scripts/check1_mcmc_summary.py 1A   (_dens_fixF over the 10 dilution seeds; scatter of medians vs sigma_post)
Reads data/mcmc_v2/*_assessment.json (run scripts/assess_run.py first). Writes data/density_central/check1{A,B}_mcmc.{json,md}.
"""
import glob
import json
import os
import re
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MC = os.path.join(REPO, 'data/mcmc_v2')
OUT = os.path.join(REPO, 'data/density_central')
FINDERS = ['bitvf', 'revolver', 'versus_harmonised', 'vide']


def row(path):
    a = json.load(open(path))
    p, c = a['pooled'], a['convergence']
    sig = [(hi - lo) / 2 for lo, hi in zip(p['q16'], p['q84'])]
    return dict(Om=p['median'][0], s8=p['median'][1], F=p['median'][2], sOm=sig[0], ss8=sig[1], sF=sig[2],
                cl=p['truth_credible_level_2d'], S=p['best_combination']['median'], sS=p['best_combination']['sigma'],
                pullS=p['best_combination']['pull'], chi2=a['fit']['chi2_min'], nu=a['fit']['nu'],
                conv=bool(c['pass'] and c['rhat_pass']), edge=p['prior_edge_fraction']['Omega_m'])


def stem_re(finder, sample, tag):
    return re.compile(rf'^halo_{finder}_{re.escape(sample)}_touch_R[\d.]+_aletheia_gauss{tag}_assessment\.json$')


def planned_rmin(path='configs/runs_check1_scatter.txt'):
    """(finder, sample) -> R_min of the check-1A run list (other R_min variants of the same sample exist from earlier tests)."""
    out = {}
    for line in open(os.path.join(REPO, path)):
        a = line.split()
        if a and not a[0].startswith('#'):
            out[(a[a.index('--finder') + 1], a[a.index('--sample') + 1])] = float(a[a.index('--rmin') + 1])
    return out


def find(finder, sample, tag, rmin=None):
    r = stem_re(finder, sample, tag)
    hits = [f for f in os.listdir(MC) if r.match(f)]
    if rmin is not None:
        hits = [f for f in hits if abs(float(re.search(r'_R([\d.]+)_aletheia', f).group(1)) - rmin) < 5e-5]  # exact cut: 21.6587 vs 21.6588 differ in bins
    assert len(hits) <= 1, hits
    return row(os.path.join(MC, hits[0])) if hits else None


def check1B():
    maps = json.load(open(os.path.join(OUT, 'check1B_cosmo_owncalib.json')))
    alias = {'seed43': '100P_s2031_d1000', 'seed44': '100P_s2032_d1000', 'sh1': '100P_sh1', 'sh2': '100P_sh2', 'sh3': '100P_sh3'}
    res, lines = {}, ['| Finder | realisation | Ω_m MAP | Ω_m median ± σ | σ8 median ± σ | truth CL | S pull | χ²/ν | conv |',
                      '|---|---|---|---|---|---|---|---|---|']
    for f in FINDERS:
        res[f] = {}
        for k, m in maps[f].items():
            # anchor = the existing 100 % run (its own calibration is the fixed-F prior)
            r = find(f, '100P', '_dens_fixF') if k == 'anchor' else find(f, alias[k], '_dens_ownF')
            if r is None:
                continue
            r['Om_map'] = m['Om']
            res[f][k] = r
            lines.append(f"| {f} | {k} | {m['Om']:.3f} | {r['Om']:.3f} ± {r['sOm']:.3f} | {r['s8']:.3f} ± {r['ss8']:.3f} | "
                         f"{r['cl']:.2f} | {r['pullS']:+.2f} | {r['chi2']:.1f}/{r['nu']} | {'ok' if r['conv'] else 'NO'} |")
    return res, lines


def check1A(finders=FINDERS, tag='_dens_fixF'):
    res, lines = {}, ['| Finder | density | n | Ω_m: mean of medians | sd(Ω_m) | mean σ_post | sd/σ | σ8: sd | sd/σ | truth CL ≤ 0.68 | all conv |',
                      '|---|---|---|---|---|---|---|---|---|---|---|']
    plan = planned_rmin()
    for f in finders:
        for d in ('900', '750', '500'):
            samples = [f'100P_d{d}'] + [f'100P_s{s}_d{d}' for s in range(2027, 2036)]
            rs = {s: find(f, s, tag, plan[(f, s)]) if tag == '_dens_fixF' else find(f, s, tag) for s in samples if tag != '_dens_fixF' or (f, s) in plan}
            rs = {s: r for s, r in rs.items() if r}
            if not rs:
                continue
            om = np.array([r['Om'] for r in rs.values()]); s8 = np.array([r['s8'] for r in rs.values()])
            sO = np.mean([r['sOm'] for r in rs.values()]); s8s = np.mean([r['ss8'] for r in rs.values()])
            sdO, sd8 = (om.std(ddof=1), s8.std(ddof=1)) if len(om) > 1 else (np.nan, np.nan)
            n68 = sum(r['cl'] <= 0.68 for r in rs.values())
            res.setdefault(f, {})[d] = dict(n=len(rs), Om_mean=om.mean(), Om_sd=sdO, sOm=sO, s8_mean=s8.mean(), s8_sd=sd8,
                                            ss8=s8s, n_in68=int(n68), all_conv=all(r['conv'] for r in rs.values()), runs=rs)
            lines.append(f"| {f} | {int(d) / 10:.0f} % | {len(rs)} | {om.mean():.3f} | {sdO:.3f} | {sO:.3f} | {sdO / sO:.2f} | "
                         f"{sd8:.4f} | {sd8 / s8s:.2f} | {n68}/{len(rs)} | {'yes' if res[f][d]['all_conv'] else 'NO'} |")
    return res, lines


def stats(rs):
    om = np.array([r['Om'] for r in rs]); s8 = np.array([r['s8'] for r in rs])
    sO = np.mean([r['sOm'] for r in rs]); s8s = np.mean([r['ss8'] for r in rs])
    return dict(n=len(rs), Om_mean=om.mean(), Om_sd=om.std(ddof=1), Om_range=np.ptp(om), sOm=sO, s8_mean=s8.mean(),
                s8_sd=s8.std(ddof=1), s8_range=np.ptp(s8), ss8=s8s, n_in68=int(sum(r['cl'] <= 0.68 for r in rs)),
                all_conv=all(r['conv'] for r in rs))


def checkN50():
    runs = {}
    for L in [f's{s}' for s in range(42, 52)] + ['sh1', 'sh2', 'sh3']:
        smp = '100P' if L[0] == 's' and L[1] != 'h' else f'100P_{L}'
        r = find('bitvf', smp, f'_dens_ownF_n50t3_{L}', 18.127) or find('bitvf', smp, f'_dens_ownF_n50t3_{L}_rulefail', 18.127)  # stricter-criteria reruns share the tag at larger R_min
        if r:
            r['rulefail'] = find('bitvf', smp, f'_dens_ownF_n50t3_{L}', 18.127) is None
            runs[L] = r
    b1 = json.load(open(os.path.join(OUT, 'check1B_mcmc.json')))
    seeds = [runs[k] for k in runs if not k.startswith('sh')]
    groups = {'BitVF Nrec50: seeds 42-51 (all)': seeds,
              'BitVF Nrec50: seeds passing R10 rule': [r for r in seeds if not r['rulefail']],
              'BitVF Nrec50: s42 + shifts sh1-3': [runs[k] for k in ('s42', 'sh1', 'sh2', 'sh3') if k in runs]}
    for f in FINDERS[1:]:
        groups[f'{f}: anchor + shifts sh1-3 (1B)'] = list(b1[f].values())
    groups['BitVF Nrec1 (placeholder): anchor+seeds43,44+sh1-3 (1B)'] = list(b1['bitvf'].values())
    lines = ['| BitVF Nrec 50 run | Ω_m median ± σ | σ8 median ± σ | truth CL | S pull | χ²/ν | R10 rule | conv |', '|---|---|---|---|---|---|---|---|']
    for k, r in runs.items():
        lines.append(f"| {k} | {r['Om']:.3f} ± {r['sOm']:.3f} | {r['s8']:.3f} ± {r['ss8']:.3f} | {r['cl']:.2f} | {r['pullS']:+.2f} | "
                     f"{r['chi2']:.1f}/{r['nu']} | {'FAIL' if r['rulefail'] else 'pass'} | {'ok' if r['conv'] else 'NO'} |")
    lines += ['', '| Group | n | Ω_m mean | sd(Ω_m)/σ_post | range/σ_post | σ8 mean | sd(σ8)/σ_post | range/σ_post | truth CL ≤ 0.68 | all conv |',
              '|---|---|---|---|---|---|---|---|---|---|']
    res = {'runs': runs, 'groups': {}}
    for g, rs in groups.items():
        if len(rs) < 2:
            continue
        s = res['groups'][g] = stats(rs)
        lines.append(f"| {g} | {s['n']} | {s['Om_mean']:.3f} | {s['Om_sd']/s['sOm']:.2f} | {s['Om_range']/s['sOm']:.2f} | {s['s8_mean']:.3f} | "
                     f"{s['s8_sd']/s['ss8']:.2f} | {s['s8_range']/s['ss8']:.2f} | {s['n_in68']}/{s['n']} | {'yes' if s['all_conv'] else 'NO'} |")
    return res, lines


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else '1B'
    res, lines = {'1B': check1B, '1A': check1A, 'N50': checkN50, 'A50': lambda: check1A(['bitvf'], '_dens_fixF_n50t3')}[which]()
    json.dump(res, open(os.path.join(OUT, ({'N50': 'bitvf_n50t3', 'A50': 'bitvf_n50t3_1A'}.get(which, f'check1{which[-1]}'))+f'_mcmc.json'), 'w'), indent=1, default=float)
    open(os.path.join(OUT, ({'N50': 'bitvf_n50t3', 'A50': 'bitvf_n50t3_1A'}.get(which, f'check1{which[-1]}'))+f'_mcmc.md'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
