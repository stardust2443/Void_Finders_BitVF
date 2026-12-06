#!/usr/bin/env python3
"""
run_versus_halos.py

Runs the VERSUS void finder on Aletheia z = 0 halo catalogues
(periodic 1000 h^-1 Mpc box, no randoms, box_like mode).

Saves raw void catalogues to:
  versus_pipeline/data/raw/voids_raw_versus_{sample}.npz
  versus_pipeline/data/raw/voids_raw_versus_{sample}.csv
  versus_pipeline/data/raw/versus_summary_{sample}.json
"""

import os
import sys
import time
import argparse
import json
import psutil
import numpy as np
import pandas as pd

from VERSUS import SphericalVoids

# Fixed simulation parameters
BOX_SIZE = 1000.0
BOX_CENTER = 500.0
BOX = np.array([BOX_SIZE, BOX_SIZE, BOX_SIZE], dtype=np.float32)
CENTER = np.array([BOX_CENTER, BOX_CENTER, BOX_CENTER], dtype=np.float32)

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
HALO_DIR = os.path.join(PROJECT_ROOT, 'data', 'halos', os.environ.get('HALO_SUBDIR', 'z0p00'))
OUT_DIR = os.path.abspath(os.path.join(HERE, '..', 'data', 'raw'))
os.makedirs(OUT_DIR, exist_ok=True)


def run_versus_sample(sample='100P', cellsize=2.0, rmin=12.0, rmax=44.0, dr=2.0,
                       void_delta=-0.8, void_overlap=True, void_merge=0.9,
                       threads=8):
    halo_path = os.path.join(HALO_DIR, f'halos_{sample}_xyz.npy')
    if not os.path.exists(halo_path):
        raise FileNotFoundError(f"Halo catalog not found: {halo_path}")

    print(f"\n==================================================================")
    print(f"Running VERSUS Void Finder for Sample {sample}")
    print(f"Halo File: {halo_path}")
    print(f"Mesh Cell Size: {cellsize:.1f} h^-1 Mpc (N_grid ~ {int(BOX_SIZE/cellsize)}^3)")
    print(f"Radii search: [{rmin:.1f}, {rmax:.1f}] in steps of {dr:.1f} h^-1 Mpc")
    print(f"Density threshold: {void_delta}, Overlap: {void_overlap}, Merge: {void_merge}")
    print(f"Threads: {threads}")
    print(f"==================================================================")

    t0 = time.time()
    process = psutil.Process()
    mem_start = process.memory_info().rss / (1024 * 1024)

    # 1. Load data
    print("Loading halo coordinates...")
    halos = np.load(halo_path)
    n_halos = len(halos)
    rho_mean = n_halos / (BOX_SIZE**3)
    print(f"Loaded {n_halos:,} haloes. Mean density: {rho_mean:.5e} h^3 Mpc^-3.")

    # 2. Instantiate SphericalVoids
    print("Initializing SphericalVoids mesh...")
    t_mesh0 = time.time()
    vf = SphericalVoids(
        data_positions=halos,
        boxsize=BOX,
        boxcenter=CENTER,
        cellsize=cellsize,
        threads=threads
    )
    t_mesh = time.time() - t_mesh0
    mem_mesh = process.memory_info().rss / (1024 * 1024)
    print(f"Mesh created in {t_mesh:.2f} s. Memory: {mem_mesh:.1f} MB (diff: {mem_mesh - mem_start:.1f} MB).")
    print(f"Mesh dimensions: {vf.nmesh}, box_like={vf.box_like}")

    # 3. Setup radii
    radii = np.arange(rmin, rmax + 0.1, dr, dtype=np.float32)
    print(f"Input Radii ({len(radii)} bins): {radii}")

    # 4. Run voidfinding
    print("Running void-finding convolutions...")
    t_vf0 = time.time()
    vf.run_voidfinding(
        radii=radii,
        void_delta=void_delta,
        void_overlap=void_overlap,
        void_merge=void_merge,
        threads=threads
    )
    t_vf = time.time() - t_vf0
    mem_vf = process.memory_info().rss / (1024 * 1024)
    t_total = time.time() - t0

    n_voids = len(vf.position)
    print(f"\nVoid-finding completed in {t_vf:.2f} s (Total wall time: {t_total:.2f} s).")
    print(f"Peak memory: {mem_vf:.1f} MB (allocated: {mem_vf - mem_start:.1f} MB).")
    print(f"Total voids found: {n_voids}")

    r_min_found = float(vf.radius.min()) if n_voids > 0 else 0.0
    r_max_found = float(vf.radius.max()) if n_voids > 0 else 0.0
    r_med_found = float(np.median(vf.radius)) if n_voids > 0 else 0.0
    r_mean_found = float(np.mean(vf.radius)) if n_voids > 0 else 0.0
    print(f"Radius distribution: min={r_min_found:.2f}, median={r_med_found:.2f}, mean={r_mean_found:.2f}, max={r_max_found:.2f} h^-1 Mpc")

    # Save to CSV and NPZ
    csv_path = os.path.join(OUT_DIR, f"voids_raw_versus_{sample}.csv")
    df = pd.DataFrame({
        'x': vf.position[:, 0],
        'y': vf.position[:, 1],
        'z': vf.position[:, 2],
        'radius': vf.radius,
        'id': vf.id
    })
    df.to_csv(csv_path, index=False)
    print(f"Saved CSV catalogue to: {csv_path}")

    npz_path = os.path.join(OUT_DIR, f"voids_raw_versus_{sample}.npz")
    np.savez_compressed(
        npz_path,
        position=vf.position,
        radius=vf.radius,
        void_id=vf.id,
        input_radii=vf.input_radii,
        counts=vf.counts,
        size_function=vf.size_function
    )
    print(f"Saved NPZ catalogue to: {npz_path}")

    # Save summary stats
    summary = {
        'sample': sample,
        'n_halos': int(n_halos),
        'rho_mean': float(rho_mean),
        'cellsize': float(cellsize),
        'nmesh': [int(x) for x in vf.nmesh],
        'void_delta': float(void_delta),
        'void_overlap': void_overlap,
        'void_merge': float(void_merge),
        'threads': int(threads),
        'input_radii': [float(r) for r in vf.input_radii],
        'counts': [int(c) for c in vf.counts],
        'total_voids': int(n_voids),
        'r_min': r_min_found,
        'r_median': r_med_found,
        'r_mean': r_mean_found,
        'r_max': r_max_found,
        'wall_time_total_s': t_total,
        'wall_time_vf_s': t_vf,
        'memory_rss_mb': mem_vf
    }
    json_path = os.path.join(OUT_DIR, f"versus_summary_{sample}.json")
    with open(json_path, 'w') as f:
        json.dump(summary, f, indent=2)
    print(f"Saved summary JSON to: {json_path}")

    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Run VERSUS on Aletheia halo catalogues.")
    parser.add_argument('--sample', type=str, default='100P', help='100P/75P/50P/30P, all, or any halos_<sample>_xyz file in data/halos/$HALO_SUBDIR')
    parser.add_argument('--cellsize', type=float, default=2.0)
    parser.add_argument('--rmin', type=float, default=12.0)
    parser.add_argument('--rmax', type=float, default=44.0)
    parser.add_argument('--dr', type=float, default=2.0)
    parser.add_argument('--delta', type=float, default=-0.8)
    parser.add_argument('--merge', type=float, default=0.9)
    parser.add_argument('--threads', type=int, default=8)
    args = parser.parse_args()

    if args.sample == 'all':
        for s in ['100P', '75P', '50P', '30P']:
            run_versus_sample(
                sample=s,
                cellsize=args.cellsize,
                rmin=args.rmin,
                rmax=args.rmax,
                dr=args.dr,
                void_delta=args.delta,
                void_merge=args.merge,
                threads=args.threads
            )
    else:
        run_versus_sample(
            sample=args.sample,
            cellsize=args.cellsize,
            rmin=args.rmin,
            rmax=args.rmax,
            dr=args.dr,
            void_delta=args.delta,
            void_merge=args.merge,
            threads=args.threads
        )
