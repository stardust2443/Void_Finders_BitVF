#!/usr/bin/env python3
"""
run_sif_halos.py  (2026-12-06)

SIF / exodus (Palmieri, github.com/lucapalmi/sif) as a fifth void finder on the Aletheia z = 0 halo samples.
exodus is a spherical-underdensity finder: a void is a sphere about a minimum of the top-hat smoothed field whose
radius is the LARGEST R at which the enclosed tracer contrast crosses the threshold, measured on the tracers
(not on the grid). At threshold -0.79 that is the same radius definition as our cleaning's rescaling
(scripts/clean_voids_halo_revolver.py: rescale_single_void), so SIF native and SIF harmonised should nearly agree;
clean_sif.py checks this.

Input : data/halos/$HALO_SUBDIR/halos_<sample>_xyz.npy  (float32, (N, 3), periodic 1000 h^-1 Mpc box)
Output: sif_pipeline/data/raw[/<tag>]/voids_raw_sif_<sample>.csv   (x, y, z, R_native, void_id)
        sif_pipeline/data/raw[/<tag>]/voids_raw_sif_<sample>.h5    (SIF's own catalogue, with metadata)
        sif_pipeline/data/raw[/<tag>]/sif_summary_<sample>.json    (settings, versions, input sha256, timings, checks)

Run in its OWN process (never import CosmoBolognaLib in the same interpreter): pysif built with AppleClang links
LLVM libomp, CBL links GCC libgomp, and two OpenMP runtimes in one process can deadlock (SIF installation docs).

  HALO_SUBDIR=z0p00 python sif_pipeline/scripts/run_sif_halos.py --sample 100P
  HALO_SUBDIR=z0p00_dil python sif_pipeline/scripts/run_sif_halos.py --sample 100P_d500
"""
import argparse
import hashlib
import json
import logging
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
BOX = 1000.0
SIF_COMMIT_EXPECTED = '833fd56c2077633c05c962a44db266d32e3fbfd9'   # lucapalmi/sif master, 2026-11-23 (tested 2026-12-06)


def halo_path(sample, subdir):
    return os.path.join(REPO, 'data', 'halos', subdir, f'halos_{sample}_xyz.npy')


def ladder(r_lo, r_hi, step):
    """Radii from r_lo to r_hi growing by (1 + step) per rung, as sif-exodus's ladder(); exodus walks it top down."""
    n = int(np.ceil(np.log(r_hi / r_lo) / np.log1p(step))) + 1
    return np.geomspace(r_lo, r_hi, n)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 24), b''):
            h.update(chunk)
    return h.hexdigest()


def enclosed_contrast(tree, centres, radii, nbar):
    """Direct tracer count of delta(<R) about each centre (periodic KD-tree), the independent check of SIF's radii."""
    n = np.array([len(tree.query_ball_point(c, r)) for c, r in zip(centres, radii)])
    return n / (nbar * 4.0 / 3.0 * np.pi * radii ** 3) - 1.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--sample', default='100P')
    ap.add_argument('--halo-dir', default=os.environ.get('HALO_SUBDIR', 'z0p00'))
    ap.add_argument('--variant', default='excursion-set',
                    choices=['excursion-set', 'excursion-peak', 'lagrangian-overlap', 'peak-gaussian'],
                    help="'peak-gaussian' = excursion-peak minima placed between nodes (exodus_raw refine_centres='gaussian')")
    ap.add_argument('--threshold', type=float, default=-0.79, help='non-linear contrast; -0.79 = our cleaning')
    ap.add_argument('--ncells', type=int, default=768, help='grid cells per side; excursion-set is grid-stable for R > 10 dx')
    ap.add_argument('--r-lo', type=float, default=8.0, help='smallest rung; ~1.5x below the smallest R you will fit')
    ap.add_argument('--r-hi', type=float, default=70.0, help='largest rung; its rung must come out EMPTY (checked)')
    ap.add_argument('--step', type=float, default=0.03, help='fractional growth per rung')
    ap.add_argument('--ordering', default='fast', choices=['legacy', 'fast'],
                    help="'fast' sorts equal depths by position: deterministic and quicker on millions of candidates")
    ap.add_argument('--threads', type=int, default=0, help='0 = all cores')
    ap.add_argument('--save-memory', action='store_true', help='grid to a scratch file: half the FFT memory, slower')
    ap.add_argument('--n-check', type=int, default=500, help='voids whose delta(<R) is recounted on the haloes')
    ap.add_argument('--tag', default='', help='sub-folder under data/raw for non-baseline settings (e.g. g1024)')
    a = ap.parse_args()

    import pysif                                   # after argparse, so --help works without the library
    from scipy.spatial import cKDTree

    logging.basicConfig(format='%(asctime)s %(name)s %(levelname)s %(message)s')
    logging.getLogger('pysif').setLevel(logging.INFO)
    pysif.system_init(threads=a.threads)

    out_dir = os.path.join(REPO, 'sif_pipeline', 'data', 'raw', a.tag)
    ck_dir = os.path.join(REPO, 'sif_pipeline', 'data', 'checkpoints')
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(ck_dir, exist_ok=True)

    # ---- tracers -----------------------------------------------------------------------------------------------
    hp = halo_path(a.sample, a.halo_dir)
    pos = np.load(hp)
    assert pos.ndim == 2 and pos.shape[1] == 3, f'{hp}: shape {pos.shape}, expected (N, 3)'
    pos = np.mod(pos.astype(np.float64), BOX)       # fold the rare x == BOX onto 0 (the grid refuses it)
    n_halo = len(pos)
    nbar = n_halo / BOX ** 3
    mps = nbar ** (-1.0 / 3.0)
    dx = BOX / a.ncells
    radii = ladder(a.r_lo, a.r_hi, a.step).astype(pysif.real)
    if radii[0] < 2 * dx:
        sys.exit(f'smallest rung {radii[0]:.2f} < 2 cells ({2 * dx:.2f}): raise --r-lo or --ncells')
    print(f'[{a.sample}] {n_halo} haloes from {os.path.relpath(hp, REPO)}; MPS {mps:.3f}, grid {a.ncells}^3 '
          f'(dx {dx:.3f} = {dx / mps:.3f} MPS; excursion-set grid-stable above R ~ {10 * dx:.1f}); '
          f'{len(radii)} rungs {radii[0]:.2f}..{radii[-1]:.2f}')

    field = pysif.field_from_numpy(*(pos[:, i].astype(pysif.real) for i in range(3)))
    grid = pysif.Grid(n_cells=a.ncells, box_length=BOX)
    grid.assign_cic(field=field)
    grid.to_density_contrast()
    n_mesh = pysif.finders.suggest_mesh_cells(n_particles=field.n_particles, box_length=BOX,
                                              max_radius=float(radii.max()))
    mesh = pysif.ChainMesh(n_cells=n_mesh, box_length=BOX, field=field, drop_indices=True, consume_field=True)

    # ---- exodus ------------------------------------------------------------------------------------------------
    stem = f'sif_{a.sample}' + (f'_{a.tag}' if a.tag else '')
    ckpt = os.path.join(ck_dir, f'{stem}.ckpt')     # a killed run resumes from here bit for bit
    presets = {'excursion-set': dict(),
               'excursion-peak': dict(overlap_fraction=1.0, seeds='minima', refine_centres='none',
                                      extend_reach=True, overlap_rule='displace'),
               'lagrangian-overlap': dict(overlap_radius='lagrangian'),
               'peak-gaussian': dict(overlap_fraction=1.0, seeds='minima', refine_centres='gaussian',
                                     extend_reach=True, overlap_rule='displace')}
    settings = presets[a.variant]
    t0 = time.time()
    cat = pysif.finders.exodus_raw(grid, mesh, radii, a.threshold, ordering=a.ordering, checkpoint=ckpt,
                                   keep_checkpoint=True, save_memory=a.save_memory, **settings)
    t_find = time.time() - t0
    C = np.asarray(cat.centres, dtype=np.float64).reshape(-1, 3)
    R = np.asarray(cat.radii, dtype=np.float64)
    print(f'[{a.sample}] exodus {a.variant}: {len(R)} voids in {t_find:.0f} s; '
          f'R min/median/max {R.min():.2f} / {np.median(R):.2f} / {R.max():.2f}')

    # ---- checks ------------------------------------------------------------------------------------------------
    # (1) the top rung must be empty: a void there was never compared with larger ones the ladder does not reach.
    #     A void found at rung r has R >= r (its enclosed contrast is below threshold at r), so R.max() < r_top.
    top_empty = bool(R.max() < radii[-1])
    # (2) radii are where delta(<R) = threshold, recounted on the haloes about SIF's own centres
    #     Only voids holding >= 100 expected haloes are recounted: below that one halo moves delta by > 0.01
    #     (shot noise of the count, not an error of SIF); falls back to all voids if too few qualify.
    rng = np.random.default_rng(0)
    big = np.where(nbar * 4.0 / 3.0 * np.pi * R ** 3 >= 100.0)[0]
    pool = big if len(big) >= 50 else np.arange(len(R))
    pick = rng.choice(pool, size=min(a.n_check, len(pool)), replace=False)
    tree = cKDTree(pos, boxsize=BOX)
    d_enc = enclosed_contrast(tree, C[pick], R[pick], nbar)
    # (3) overlap: excursion-set and lagrangian-overlap may not overlap on their own radii (Eulerian for the first)
    pair_tree = cKDTree(C, boxsize=BOX)
    pairs = pair_tree.query_pairs(2.0 * R.max(), output_type='ndarray')
    if len(pairs):
        dd = C[pairs[:, 0]] - C[pairs[:, 1]]
        dd -= BOX * np.round(dd / BOX)
        dist = np.linalg.norm(dd, axis=1)
        n_touch = int(np.sum(dist < R[pairs[:, 0]] + R[pairs[:, 1]]))
    else:
        n_touch = 0
    checks = {'top_rung_empty': top_empty, 'delta_enc_median': float(np.median(d_enc)),
              'delta_enc_p16_p84': [float(np.percentile(d_enc, 16)), float(np.percentile(d_enc, 84))],
              'n_rechecked': int(len(pick)), 'recheck_min_expected_haloes': 100 if pool is big else 0,
              'n_overlapping_pairs_eulerian': n_touch,
              'centres_in_box': bool(C.min() >= 0.0 and C.max() <= BOX)}
    print(f'[{a.sample}] checks: top rung empty {top_empty}; delta(<R) recount median {checks["delta_enc_median"]:+.4f} '
          f'[16-84 {checks["delta_enc_p16_p84"][0]:+.4f}, {checks["delta_enc_p16_p84"][1]:+.4f}] on {len(pick)} voids; '
          f'overlapping pairs (Eulerian R) {n_touch}')
    if not top_empty:
        print(f'  WARNING: largest void {R.max():.2f} reaches the top rung {radii[-1]:.2f}: raise --r-hi and rerun')
    if abs(checks['delta_enc_median'] - a.threshold) > 0.01:
        print(f'  WARNING: recounted delta(<R) median differs from the threshold by more than 0.01')

    # ---- write -------------------------------------------------------------------------------------------------
    order = np.lexsort((C[:, 2], C[:, 1], C[:, 0]))   # position order, as clean_voids_halo.py does for BitVF
    df = pd.DataFrame({'x': C[order, 0], 'y': C[order, 1], 'z': C[order, 2], 'R_native': R[order],
                       'void_id': np.arange(len(R))})
    csv = os.path.join(out_dir, f'voids_raw_sif_{a.sample}.csv')
    df.to_csv(csv, index=False)
    for k, v in (('threshold', float(a.threshold)), ('variant', a.variant), ('sample', a.sample),
                 ('halo_dir', a.halo_dir), ('n_cells', int(a.ncells))):
        cat.set_metadata(k, v)
    try:
        pysif.io.write_catalogue_hdf5(os.path.join(out_dir, f'voids_raw_sif_{a.sample}.h5'), cat)
    except Exception as e:                                         # a build without HDF5 still has the CSV
        print(f'  (HDF5 copy not written: {e})')
    try:
        commit = subprocess.run(['git', '-C', os.environ.get('SIF_SRC', os.path.expanduser('~/projects/sif')),
                                 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip() or None
    except Exception:
        commit = None
    meta = {'sample': a.sample, 'halo_file': os.path.relpath(hp, REPO), 'halo_sha256': sha256(hp),
            'n_halos': int(n_halo), 'mps': mps, 'variant': a.variant, 'exodus_raw_settings': settings,
            'ordering': a.ordering, 'threshold': a.threshold, 'n_cells': a.ncells, 'dx': dx,
            'ladder': {'r_lo': a.r_lo, 'r_hi': a.r_hi, 'step': a.step, 'n_rungs': int(len(radii))},
            'search_factor': 1.5, 'deconvolution': 'full', 'assignment': 'cic',
            'pysif_version': getattr(pysif, '__version__', 'n/a'), 'sif_commit_checked_out': commit,
            'sif_commit_tested': SIF_COMMIT_EXPECTED, 'threads': a.threads, 'seconds_exodus': t_find,
            'n_voids': int(len(R)), 'R_min': float(R.min()), 'R_median': float(np.median(R)), 'R_max': float(R.max()),
            'checks': checks}
    with open(os.path.join(out_dir, f'sif_summary_{a.sample}.json'), 'w') as f:
        json.dump(meta, f, indent=2)
    os.remove(ckpt)                                # the catalogue is safely written
    print(f'[{a.sample}] wrote {os.path.relpath(csv, REPO)} (+ .h5, summary json)')
    pysif.system_finalise()


if __name__ == '__main__':
    main()
