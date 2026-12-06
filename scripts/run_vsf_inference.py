#!/usr/bin/env python3
"""
run_vsf_inference.py  (MCMC engine v2, 2026-11-08)

One run = one data vector, one seed:
  1. load the data product (DM 250 box or Aletheia halo voids),
  2. calibrate b_void at the fiducial cosmology (VOID_FIDUCIAL, default aletheia),
  3. sample (Omega_m, sigma8, b_void) with walkers drawn from the prior,
  4. stop when N/tau_max >= 50 and tau is stable to 1 % (or at --max-steps),
  5. write <out>/<label>_<fiducial>_<prior>_seed<k>.json (+ .h5/.npz chain).
Run several seeds, then: python scripts/assess_run.py <out>/<label>_<fiducial>_<prior>

Examples
  # DM 20 % TOUCH, calibrated b_void prior, 4 seeds on 4 cores each
  for s in 0 1 2 3; do python scripts/run_vsf_inference.py --tracer dm --sample 20p \\
        --overlap touch --seed $s --ncores 4 & done
  # halo 100P BitVF, flat b_void prior
  python scripts/run_vsf_inference.py --tracer halo --sample 100P --finder bitvf --bvoid-prior flat
  # calibration only (fast)
  python scripts/run_vsf_inference.py --tracer dm --sample 5p --calibrate-only
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from voidpipe.cosmology import fiducial, halo_b_eff        # noqa: E402
from voidpipe.mcmc import (load_dm, load_halo, VdnModel, calibrate_bvoid,  # noqa: E402
                           Posterior, run_sampler, REPO)


def parse():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--tracer', choices=['dm', 'halo'], required=True)
    ap.add_argument('--sample', required=True, help="dm: 20p/10p/5p/2_5p; halo: 100P/75P/50P/30P")
    ap.add_argument('--overlap', default='touch', choices=['touch', 'center'])
    ap.add_argument('--finder', default='bitvf', choices=['bitvf', 'revolver', 'versus_native', 'versus_harmonised', 'vide', 'versus_native_touch', 'vide_native', 'versus_native60', 'bitvf_native', 'revolver_native'], help='halo tracer only')
    ap.add_argument('--rmin', type=float, default=None)
    ap.add_argument('--beff-sample', default=None, help='halo: take b_eff from this sample (dilutions: the parent, D18)')
    ap.add_argument('--delta-v', type=float, default=None, help='void threshold of the model (default: config, -0.79); -0.8 for native VERSUS')
    ap.add_argument('--cov-dir', default=None, help='dm only (default data/cov_jk_64_v2)')
    ap.add_argument('--bvoid-prior', default='calibrated',
                    help="'calibrated' (N(b_cal, sigma_cal)), 'flat', 'scaled:K' (width K*sigma_cal), or 'gauss:MU,SIG' (external)")
    ap.add_argument('--bgrid', type=float, nargs=2, default=(0.80, 1.80))
    ap.add_argument('--om-range', type=float, nargs=2, default=(0.10, 0.60))
    ap.add_argument('--s8-range', type=float, nargs=2, default=(0.50, 1.20))
    ap.add_argument('--nwalkers', type=int, default=64)
    ap.add_argument('--max-steps', type=int, default=50000)
    ap.add_argument('--check-every', type=int, default=500)
    ap.add_argument('--moves', default='stretch', choices=['stretch', 'de'])
    ap.add_argument('--min-n-over-tau', type=float, default=50,
                    help='stop once N/tau_max reaches this (default 50; use 100 for hard posteriors). Resuming a finished run continues its HDF5 chain')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--ncores', type=int, default=1)
    ap.add_argument('--out-dir', default=os.path.join(REPO, 'data', 'mcmc_v2'))
    ap.add_argument('--tag', default='')
    ap.add_argument('--calibrate-only', action='store_true')
    ap.add_argument('--print-stem', action='store_true', help='print the run stem (for the queue) and exit')
    return ap.parse_args()


def main():
    try:
        sys.stdout.reconfigure(line_buffering=True)   # progress visible in redirected logs
    except Exception:
        pass
    a = parse()
    fid = fiducial()
    if a.print_stem:   # cheap: no data loading, no CBL
        from voidpipe.cosmology import halo_rmin
        from voidpipe.config import load_config
        if a.tracer == 'dm':
            r = a.rmin if a.rmin is not None else load_config()['dm_scale_cuts'][a.sample]
            lab = f'dm_{a.sample}_{a.overlap}_R{float(r):g}'
        else:
            r = a.rmin if a.rmin is not None else halo_rmin(a.sample, finder=a.finder)
            lab = f'halo_{a.finder}_{a.sample}_{a.overlap}_R{float(r):g}'
        p = a.bvoid_prior
        ptag = ('flat' if p == 'flat' else 'cal' if p == 'calibrated' else 'gauss' if p.startswith('gauss:')
                else f"cal{float(p.split(':')[1]):g}x")
        print(f'{lab}_{fid["name"]}_{ptag}{a.tag}')
        return
    if a.tracer == 'dm':
        dv = load_dm(a.sample, a.overlap, a.rmin, a.cov_dir)
        b_eff = 1.0001
    else:
        dv = load_halo(a.sample, a.overlap, a.rmin, a.finder)
        b_eff = halo_b_eff(a.beff_sample or a.sample)
    model = VdnModel(b_eff, fid, delta_v_NL=a.delta_v)
    print(f'[{dv.label}] fiducial={fid["name"]} (Om={fid["Omega_m"]}, s8={fid["sigma8"]:.4f}) '
          f'b_eff={b_eff:.4f} p={dv.p} Hartlap={dv.hartlap:.3f}')

    import time as _t
    model(fid['Omega_m'], fid['sigma8'], 1.1, dv.r)          # warm-up: library load + call-mode check
    _t0 = _t.time()
    for _ in range(50):
        model(fid['Omega_m'], fid['sigma8'], 1.1, dv.r)
    t_eval = (_t.time() - _t0) / 50
    print(f'[{dv.label}] CBL call mode: {"vector (one P(k) build per likelihood)" if model.use_vector else "scalar (per radius)"}  {model.vector_check}')
    print(f'[{dv.label}] one likelihood evaluation = {1e3 * t_eval:.1f} ms  ->  64 walkers x 5000 steps ~ '
          f'{64 * 5000 * t_eval / 3600:.1f} core-hours')
    cal = calibrate_bvoid(dv, model, tuple(a.bgrid))
    cal['t_eval_s'] = t_eval
    cal['cbl_vector_check'] = model.vector_check
    print(f'[{dv.label}] calibration: b_void={cal["b_void"]:.4f} +/- {cal["sigma"]:.4f}  '
          f'chi2/nu={cal["chi2"]:.2f}/{cal["nu"]}  p={cal["p_value"]:.3f}  edge={cal["at_grid_edge"]}')
    if cal['at_grid_edge']:
        print('  WARNING: calibration interval touches the grid edge; widen --bgrid (b_void must stay > 0.79).')

    os.makedirs(a.out_dir, exist_ok=True)
    stem = f'{dv.label}_{fid["name"]}'
    if a.delta_v is not None:
        stem += f'_dv{abs(a.delta_v):g}'
    if a.calibrate_only:
        with open(os.path.join(a.out_dir, stem + '_calibration.json'), 'w') as f:
            json.dump({'data': dv.label, 'meta': dv.meta, 'b_eff': b_eff, 'calibration': cal, 'fiducial': fid}, f, indent=2)
        return

    if a.bvoid_prior == 'flat':
        prior, ptag = None, 'flat'
    elif a.bvoid_prior == 'calibrated':
        prior, ptag = (cal['b_void'], cal['sigma']), 'cal'
    elif a.bvoid_prior.startswith('scaled:'):
        k = float(a.bvoid_prior.split(':')[1])
        prior, ptag = (cal['b_void'], k * cal['sigma']), f'cal{k:g}x'
    elif a.bvoid_prior.startswith('gauss:'):     # external prior, e.g. predicted from the F(b_eff sigma_8) relation
        mu, sg = (float(v) for v in a.bvoid_prior.split(':')[1].split(','))
        prior, ptag = (mu, sg), 'gauss'
        print(f'[{dv.label}] external b_void prior N({mu:.4f}, {sg:.4f}); calibrated value here: {cal["b_void"]:.4f} +- {cal["sigma"]:.4f}')
    else:
        raise SystemExit(f'unknown --bvoid-prior {a.bvoid_prior}')
    bounds = [tuple(a.om_range), tuple(a.s8_range), (max(a.bgrid[0], model.bmin + 1e-3), a.bgrid[1])]
    post = Posterior(dv, model, bounds, prior)

    run_stem = f'{stem}_{ptag}{a.tag}'
    out = os.path.join(a.out_dir, f'{run_stem}_seed{a.seed}')
    print(f'[{dv.label}] sampling: {a.nwalkers} walkers, moves={a.moves}, seed={a.seed}, ncores={a.ncores}, '
          f'max {a.max_steps} steps -> {out}')
    res = run_sampler(post, out, a.nwalkers, a.seed, a.max_steps, a.check_every, moves=a.moves, ncores=a.ncores,
                      min_n_over_tau=a.min_n_over_tau)
    summary = {'run_stem': run_stem, 'data': dv.label, 'meta': dv.meta, 'p': dv.p, 'hartlap': dv.hartlap,
               'b_eff': b_eff, 'fiducial': fid, 'calibration': cal, 'bvoid_prior': prior,
               'bounds': bounds, 'sampler': res}
    with open(out + '.json', 'w') as f:
        json.dump(summary, f, indent=2)
    print(f'[{dv.label}] done: converged={res["converged"]} after {res["iterations"]} steps '
          f'({res["wall_time_s"]:.0f} s). Assess with: python scripts/assess_run.py {os.path.join(a.out_dir, run_stem)}')


if __name__ == '__main__':
    main()
