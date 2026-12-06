#!/usr/bin/env python3
"""
rmin_scan_all.py  (2026-11-18) — R_min by chi2_red ~ 1, independently for every finder and mass
selection; no cosmology for a catalogue that never reaches it (decisions D12, D13, D15 in docs/decisions.md).

For every finder x sample with a VSF/JK product, calibrates F (= b_void) at the Aletheia truth for each candidate
R_min (the VSF bin centres) and applies one fixed selection rule:
    R_min = the smallest cut with  nu >= NU_MIN (default 2)  and  p(chi2, nu) >= P_MIN (default 0.05),
    and F at the next larger usable cut within 1 sigma (stability);
    if none: FAIL -> no cosmological analysis for that catalogue.
Also flags F at the edge of the b_void grid and F > 1.5 (Vdn only known to be monotonic in b_void up to ~1.5).

Usage (Mac, CBL; ~10-40 min for everything):
  python scripts/rmin_scan_all.py                       # all finders, all available samples
  python scripts/rmin_scan_all.py --finders versus_native60 --samples 100P
Output: data/rmin_scan/rmin_scan.json + rmin_scan_table.txt

Fixed-F mode (2026-11-20, central density test, D18): --fix-F MU,SIG keeps the calibration from the 100 % sample.
    chi2(R_min) = min_F [ chi2_VSF(F) + ((F - MU)/SIG)^2 ],  nu = number of bins (p data + 1 prior datum - 1 parameter);
    SIG = 0 -> F fixed exactly. Rule: smallest cut with >= NU_MIN + 1 bins and p >= P_MIN (no F-stability test:
    F is not free). The free-F fit is kept as a diagnostic (pull of F_free against MU). --beff-sample sets the b_eff
    (default: each sample's own; for dilutions pass the parent, e.g. 100P).
"""
import argparse, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from voidpipe.cosmology import fiducial, halo_b_eff          # noqa: E402
from voidpipe.mcmc import load_halo, VdnModel, calibrate_bvoid, chi2_sf, chi2, model_grid   # noqa: E402

FINDERS = ['bitvf', 'revolver', 'bitvf_native', 'revolver_native', 'versus_native60', 'vide_native']
SAMPLES = ['100P', '75P', '50P', '30P', 'B30_50', 'B50_75', 'B75_100', 'B100_200', 'B200_500', 'B500_inf']
DELTA_V = {'versus_native60': -0.8, 'versus_native_touch': -0.8}      # VERSUS's own threshold; others: config (-0.79)
REPO = os.path.abspath(os.path.join(HERE, '..'))


def candidates(finder, sample):
    """All bin centres >= 12 that leave >= 2 bins (with >= VOID_MIN_COUNT voids) in the data vector."""
    try:
        dv = load_halo(sample, 'touch', 12.0, finder)
    except (FileNotFoundError, ValueError, KeyError):
        return None
    return [float(r) for r in dv.r[:-1]]


def fixed_F_fit(dv, model, mu, sig, step=0.0005):
    """chi2 of the VSF with F tied to N(mu, sig) (sig = 0: fixed); nu = number of bins."""
    half = max(5 * sig, 2 * step)                     # >= 2 steps so the glitch median has neighbours
    b = np.arange(mu - half, mu + half + step / 2, step)
    M, _ = model_grid(model, model.fid, b, dv.r)
    c2 = np.array([chi2(dv, M[i]) if np.all(np.isfinite(M[i])) else np.inf for i in range(len(b))])
    if sig > 0:
        c2 = c2 + ((b - mu) / sig) ** 2
        i0 = int(np.argmin(c2))
    else:
        i0 = int(np.argmin(np.abs(b - mu)))
    nu = dv.p
    return {'F': float(b[i0]), 'chi2': float(c2[i0]), 'nu': nu, 'p': chi2_sf(float(c2[i0]), nu)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--finders', nargs='+', default=FINDERS); ap.add_argument('--samples', nargs='+', default=SAMPLES)
    ap.add_argument('--p-min', type=float, default=0.05); ap.add_argument('--nu-min', type=int, default=2)
    ap.add_argument('--step', type=float, default=0.001)
    ap.add_argument('--fix-F', default=None, help='MU,SIG: calibration fixed at the 100 %% value (SIG 0 = exact)')
    ap.add_argument('--beff-sample', default=None, help='take b_eff from this sample (dilutions: the parent)')
    ap.add_argument('--out-dir', default=os.path.join(REPO, 'data', 'rmin_scan'))
    a = ap.parse_args()
    f = fiducial(); os.makedirs(a.out_dir, exist_ok=True)
    fix = tuple(float(v) for v in a.fix_F.split(',')) if a.fix_F else None
    res, lines = [], [f"# rule: smallest R_min with nu >= {a.nu_min}, p >= {a.p_min}, F stable (next cut within 1 sigma); "
                      f"VOID_MIN_COUNT={os.environ.get('VOID_MIN_COUNT', '20')}; fiducial {f['name']}",
                      f"{'finder':17s} {'sample':9s} {'R_min':>6s} {'F':>7s} {'sigma':>7s} {'chi2/nu':>10s} {'p':>6s}  verdict"]
    for fd in a.finders:
        for s in a.samples:
            cands = candidates(fd, s)
            if cands is None:
                continue
            model = VdnModel(halo_b_eff(a.beff_sample or s), f, delta_v_NL=DELTA_V.get(fd))
            hi = 4.0 if fd.startswith('versus') else 2.6
            scan, t0 = [], time.time()
            for r in cands:
                try:
                    dv = load_halo(s, 'touch', r, fd)
                except ValueError:
                    continue
                if dv.p - 1 < 1:
                    continue
                c = calibrate_bvoid(dv, model, (model.bmin + 0.02, hi), step=a.step)
                x = {'rmin': r, 'p_bins': dv.p, 'F': c['b_void'], 'sigma': c['sigma'], 'chi2': c['chi2'], 'nu': c['nu'],
                     'p': c['p_value'], 'edge': c['at_grid_edge'], 'glitches': len(c.get('model_glitches', []))}
                if fix:
                    # self-check: F tied exactly at the free best fit reproduces the free-F chi2. Sub-0.2 % Vdn glitches
                    # (below the model_grid filter tolerance) can put the free minimum on a false dip: |dchi2| <~ 0.1
                    # (R07, 20 Nov); a real bug would be far larger.
                    chk = fixed_F_fit(dv, model, c['b_void'], 0.0)
                    x['selfcheck_dchi2'] = chk['chi2'] - c['chi2']
                    assert abs(x['selfcheck_dchi2']) <= 0.5 + 3e-3 * c['chi2'], (chk['chi2'], c['chi2'])
                    ff = fixed_F_fit(dv, model, *fix)
                    x.update({'F_free': x['F'], 'sigma_free': x['sigma'], 'chi2_free': x['chi2'], 'nu_free': x['nu'],
                              'pull_free': (x['F'] - fix[0]) / np.hypot(x['sigma'], fix[1]),
                              'F': ff['F'], 'sigma': fix[1], 'chi2': ff['chi2'], 'nu': ff['nu'], 'p': ff['p'], 'edge': False})
                scan.append(x)
            sel = None
            if fix:
                sel = next((x for x in scan if x['p_bins'] >= a.nu_min + 1 and x['p'] >= a.p_min), None)
            for i, x in enumerate([] if fix else scan):
                if x['nu'] >= a.nu_min and x['p'] is not None and x['p'] >= a.p_min and not x['edge']:
                    nxt = next((y for y in scan[i + 1:] if not y['edge']), None)
                    x['stable'] = None if nxt is None else bool(abs(nxt['F'] - x['F']) <= max(x['sigma'], nxt['sigma']))
                    if x['stable'] is not False:
                        sel = x; break
            verdict = 'FAIL (no R_min with chi2_red ~ 1)' if sel is None else ('PASS' + (' [F>1.5: check monotonicity]' if sel['F'] > 1.5 else ''))
            res.append({'finder': fd, 'sample': s, 'delta_v': model.delta_v_NL, 'selected': sel, 'verdict': verdict, 'scan': scan})
            if sel:
                lines.append(f"{fd:17s} {s:9s} {sel['rmin']:6.1f} {sel['F']:7.4f} {sel['sigma']:7.4f} {sel['chi2']:6.2f}/{sel['nu']:<3d} {sel['p']:6.3f}  {verdict}")
            else:
                best = min(scan, key=lambda x: x['chi2'] / max(x['nu'], 1)) if scan else None
                lines.append(f"{fd:17s} {s:9s} {'-':>6s} {'':7s} {'':7s} {'':10s} {'':6s}  {verdict}"
                             + (f"; best chi2/nu {best['chi2']:.1f}/{best['nu']} at R {best['rmin']:.1f}" if best else ''))
            print(lines[-1], f'  [{time.time() - t0:.0f} s, {len(scan)} cuts]', flush=True)
    json.dump(res, open(os.path.join(a.out_dir, 'rmin_scan.json'), 'w'), indent=1)
    open(os.path.join(a.out_dir, 'rmin_scan_table.txt'), 'w').write('\n'.join(lines) + '\n')
    print('written', os.path.join(a.out_dir, 'rmin_scan_table.txt'))


if __name__ == '__main__':
    main()
