#!/usr/bin/env python3
"""
run_bitvf_halos.py

Runs BitVFbox void identification on the Aletheia halo catalogues (z=0.0).
Parameters aligned with Sartori et al. 2026 / CosmoBolognaLib:
- cell_size: 1.0 (in units of MPS)
- threshold: 1e-2
- Nrec: 1 or 8
"""
import os, sys, time
CBL_HOME = os.environ['CBL_HOME']
sys.path.insert(0, os.path.join(CBL_HOME, 'Python'))
os.environ.setdefault('DYLD_LIBRARY_PATH', CBL_HOME)
import CosmoBolognaLib as cbl

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, '..', 'data', 'halos', 'z0p00')

import argparse
parser = argparse.ArgumentParser()
parser.add_argument('--sample', type=str, default='100P', help='label; z=0 cumulative: 30P/50P/75P/100P; bins: e.g. B30_50')
parser.add_argument('--halo-dir', default=None, help='subdirectory of data/halos holding halos_<sample>_xyz.dat (default z0p00)')
parser.add_argument('--nrec', type=int, default=1)
parser.add_argument('--seed', type=int, default=42)
parser.add_argument('--threshold', type=float, default=1e-2, help='reconstruction convergence threshold (0 = max precision, 1 = skip swaps)')
parser.add_argument('--sigma', type=float, default=0.0, help='Gaussian smoothing of the divergence, in units of MPS')
parser.add_argument('--cell-size', type=float, default=1.0, help='grid cell size, in units of MPS')
args = parser.parse_args()

sample = args.sample
# output tree: $VOIDS_HALO_DIR if set, else voids_halo (Nrec 1) or voids_halo_nrec<N> -- Nrec=1 products are never overwritten
VOIDS_SUB = os.environ.get('VOIDS_HALO_DIR') or ('voids_halo' if args.nrec == 1 else f'voids_halo_nrec{args.nrec}')
OUT_DIR = os.path.join(HERE, '..', 'data', VOIDS_SUB, 'raw') + '/'
os.makedirs(OUT_DIR, exist_ok=True)
DATA_DIR = os.path.join(HERE, '..', 'data', 'halos', args.halo_dir) if args.halo_dir else DATA_DIR
tracer_file = os.path.join(DATA_DIR, f"halos_{sample}_xyz.dat")
output_file = f"raw_bitvf_{sample}_Nrec{args.nrec}.dat"

col_trac = [0, 1, 2]
Nrec = args.nrec
threshold = args.threshold
sigma = args.sigma
cell_size = args.cell_size
printDispl = False
printDiv = False
printGal = False
delimiter = ' '
comment = '#'
seed = args.seed

print(f"=== Running BitVF on {sample}: Nrec={Nrec} threshold={threshold:g} sigma={sigma:g} MPS cell={cell_size:g} MPS seed={seed} -> {OUT_DIR}{output_file} ===", flush=True)
t0 = time.time()
try:
    # CBL master >= 2026-09 signature: string column indices, use_sm_mps_units after sigma, id_column,
    # RSD/reconstruction options, seed last (25th argument)
    bv = cbl.bitvf.BitVFbox(
        tracer_file, [str(c) for c in col_trac], Nrec, threshold, sigma,
        True,                      # use_sm_mps_units: sigma in units of the mean particle separation
        cell_size, printDispl, printDiv, printGal,
        '',                        # id_column (none)
        OUT_DIR, output_file, delimiter, comment,
        False, False, False,       # perform_recons, printRecCat, save_zspace_voids
        None, 0., 0., 2, 0., False,  # cosmology, redshift, bias, los_axis, rsd_smoothing_scale, rsd_weight_by_realizations
        seed)
    print("(BitVFbox: master >= 2026-09 interface)", flush=True)
except TypeError:
    # older CBL builds (thesis_arun, April 2026): integer columns, 14 arguments
    bv = cbl.bitvf.BitVFbox(
        tracer_file, col_trac, Nrec, threshold, sigma, cell_size,
        printDispl, printDiv, printGal, OUT_DIR, output_file, delimiter, comment, seed)
    print("(BitVFbox: legacy interface)", flush=True)
t1 = time.time()
print(f"=== Successfully completed {sample} in {t1 - t0:.2f} seconds ===")
