#!/usr/bin/env python3
"""
clean_versus_harmonised.py

Cleans void catalogues (VERSUS or BitVF) using the exact thesis cleaning protocol:
1. Border cut on raw centres: keep centres >= BORDER_PAD (20 h^-1 Mpc) from faces.
2. Rescale each void using halo cKDTree to delta_th = -0.79 with periodic minimum image convention.
3. Remove overlaps using 'touch' criterion (non-overlapping spheres).
4. Save harmonised catalogues to:
   versus_pipeline/data/harmonised/cleaned_voids_{finder}_{sample}_touch.csv
"""

import os
import sys
import time
import argparse
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
HALO_DIR = os.path.join(PROJECT_ROOT, 'data', 'halos', os.environ.get('HALO_SUBDIR', 'z0p00'))
RAW_VERSUS_DIR = os.path.abspath(os.path.join(HERE, '..', 'data', 'raw'))
RAW_BITVF_DIR = os.path.join(PROJECT_ROOT, 'data', 'voids_halo', 'raw')
OUT_DIR = os.path.abspath(os.path.join(HERE, '..', 'data', 'harmonised'))
EXISTING_CLEAN_DIR = os.path.join(PROJECT_ROOT, 'data', 'voids_halo', 'cleaned')
os.makedirs(OUT_DIR, exist_ok=True)

BOX = 1000.0  # h^-1 Mpc
BORDER_PAD = 20.0
DELTA_TH = -0.79
R_MAX_PROBE = 45.0


def rescale_void(center, kdtree, halos, rho_mean, delta_th=DELTA_TH, r_max=R_MAX_PROBE):
    idx = kdtree.query_ball_point(center, r_max)
    if len(idx) < 4:
        return None
    # Periodic minimum image convention
    diff = halos[idx] - center
    diff -= BOX * np.round(diff / BOX)
    dists = np.sort(np.linalg.norm(diff, axis=1))

    r_mid = 0.5 * (dists[:-1] + dists[1:])
    cum_count = np.arange(1, len(r_mid) + 1, dtype=float)
    vol = (4.0 / 3.0) * np.pi * r_mid ** 3
    delta = cum_count / (rho_mean * vol) - 1.0

    below = delta <= delta_th
    if not below.any():
        return None
    last_below = np.where(below)[0][-1]
    if last_below == len(r_mid) - 1:
        return r_mid[last_below]
    r0, r1 = r_mid[last_below], r_mid[last_below + 1]
    d0, d1 = delta[last_below], delta[last_below + 1]
    if d1 == d0:
        return r0
    return r0 + (r1 - r0) * (delta_th - d0) / (d1 - d0)


def remove_overlaps(coords, radii, criterion='touch'):
    n = len(coords)
    keep = np.ones(n, dtype=bool)
    if n == 0:
        return keep
    order = np.argsort(-radii)  # largest first
    kdtree = cKDTree(coords, boxsize=BOX)
    r_max = float(radii.max())

    for i in order:
        if not keep[i]:
            continue
        ci = coords[i]
        ri = radii[i]
        search_R = ri if criterion == 'center' else (ri + r_max)
        cand = kdtree.query_ball_point(ci, search_R)

        for j in cand:
            if j == i or not keep[j] or radii[j] >= ri:
                continue
            diff = coords[j] - ci
            diff -= BOX * np.round(diff / BOX)
            d = np.linalg.norm(diff)

            if criterion == 'center':
                if d < ri:
                    keep[j] = False
            elif criterion == 'touch':
                if d < ri + radii[j]:
                    keep[j] = False
    return keep


def clean_catalogue(sample='100P', finder='versus', delta_th=DELTA_TH):
    print(f"\n==================================================================")
    print(f"Cleaning {finder.upper()} Catalogue for Sample {sample} to delta_th = {delta_th}")
    print(f"==================================================================")

    # 1. Load raw centres
    if finder == 'versus':
        raw_path = os.path.join(RAW_VERSUS_DIR, f"voids_raw_versus_{sample}.csv")
        if not os.path.exists(raw_path):
            raise FileNotFoundError(f"Raw VERSUS void catalogue not found: {raw_path}")
        raw_df = pd.read_csv(raw_path)
    elif finder == 'bitvf':
        raw_path = os.path.join(RAW_BITVF_DIR, f"voids_raw_bitvf_{sample}_Nrec1.dat")
        if not os.path.exists(raw_path):
            raise FileNotFoundError(f"Raw BitVF void catalogue not found: {raw_path}")
        raw_df = pd.read_csv(raw_path, sep=r'\s+', comment='#', header=None,
                             names=['x', 'y', 'z', 'radius', 'r_ext', 'delta_2MPS', 'delta_avg'])
    else:
        raise ValueError(f"Unknown finder: {finder}")

    print(f"Loaded {len(raw_df)} raw void candidates from {raw_path}")

    # 2. Border cut on raw centres
    mask_box = (
        (raw_df['x'] >= BORDER_PAD) & (raw_df['x'] <= BOX - BORDER_PAD) &
        (raw_df['y'] >= BORDER_PAD) & (raw_df['y'] <= BOX - BORDER_PAD) &
        (raw_df['z'] >= BORDER_PAD) & (raw_df['z'] <= BOX - BORDER_PAD)
    )
    raw_box = raw_df[mask_box].copy()
    coords = raw_box[['x', 'y', 'z']].values
    print(f"After border cut (>= {BORDER_PAD} h^-1 Mpc): {len(coords)} candidate centres.")

    # 3. Load haloes
    halo_dat = os.path.join(HALO_DIR, f"halos_{sample}_xyz.dat")
    halo_npy = os.path.join(HALO_DIR, f"halos_{sample}_xyz.npy")
    if os.path.exists(halo_dat):
        print(f"Loading haloes from {halo_dat}...")
        halos = np.loadtxt(halo_dat)
    else:
        print(f"Loading haloes from {halo_npy}...")
        halos = np.load(halo_npy).astype(np.float64)

    n_halos = len(halos)
    rho_mean = n_halos / (BOX ** 3)
    print(f"Loaded {n_halos:,} haloes. Mean density: {rho_mean:.5e} h^3 Mpc^-3. Building KDTree...")
    t0 = time.time()
    kdtree = cKDTree(halos, boxsize=BOX)
    print(f"KDTree built in {time.time() - t0:.2f} s.")

    # 4. Rescale radii
    print(f"Rescaling void radii to delta_th = {delta_th}...")
    t0 = time.time()
    rescaled_radii = []
    valid_indices = []

    for idx, center in enumerate(coords):
        r_resc = rescale_void(center, kdtree, halos, rho_mean, delta_th=delta_th)
        if r_resc is not None and r_resc > 0.0:
            rescaled_radii.append(r_resc)
            valid_indices.append(idx)

    t_resc = time.time() - t0
    print(f"Rescaling completed in {t_resc:.1f} s. Valid underdense voids: {len(valid_indices)}/{len(coords)} ({len(valid_indices)/len(coords)*100:.1f}%).")

    coords_valid = coords[valid_indices]
    radii_valid = np.array(rescaled_radii)

    # 5. Overlap removal: TOUCH
    print("Applying strict TOUCH overlap exclusion (largest first)...")
    t0 = time.time()
    keep_mask = remove_overlaps(coords_valid, radii_valid, criterion='touch')
    coords_clean = coords_valid[keep_mask]
    radii_clean = radii_valid[keep_mask]
    t_ov = time.time() - t0
    print(f"TOUCH overlap removal completed in {t_ov:.2f} s. Final cleaned voids: {len(radii_clean)}.")
    print(f"Cleaned R stats: min={radii_clean.min():.2f}, median={np.median(radii_clean):.2f}, mean={radii_clean.mean():.2f}, max={radii_clean.max():.2f} h^-1 Mpc")

    # Save cleaned catalogue
    out_df = pd.DataFrame({
        'x': coords_clean[:, 0],
        'y': coords_clean[:, 1],
        'z': coords_clean[:, 2],
        'R_resc': radii_clean
    })
    out_fname = f"cleaned_voids_{finder}_{sample}_touch.csv"
    out_path = os.path.join(OUT_DIR, out_fname)
    out_df.to_csv(out_path, index=False)
    print(f"Saved cleaned catalogue to: {out_path}\n")
    return out_path


def test_bitvf_reproduction(sample='100P'):
    """Verify that running clean_catalogue on BitVF centres reproduces existing cleaned catalogue."""
    print(f"=== Testing BitVF Reproduction on Sample {sample} ===")
    test_out = clean_catalogue(sample=sample, finder='bitvf')
    ref_path = os.path.join(EXISTING_CLEAN_DIR, f"cleaned_voids_halo_{sample}_touch.csv")
    
    df_test = pd.read_csv(test_out)
    df_ref = pd.read_csv(ref_path)

    print(f"Test voids: {len(df_test)}, Reference voids: {len(df_ref)}")
    assert len(df_test) == len(df_ref), f"Count mismatch: {len(df_test)} vs {len(df_ref)}"
    
    # Check max difference in coordinates and radii
    diff_x = np.max(np.abs(df_test['x'].values - df_ref['x'].values))
    diff_y = np.max(np.abs(df_test['y'].values - df_ref['y'].values))
    diff_z = np.max(np.abs(df_test['z'].values - df_ref['z'].values))
    diff_r = np.max(np.abs(df_test['R_resc'].values - df_ref['R_resc'].values))
    print(f"Max differences: dx={diff_x:.2e}, dy={diff_y:.2e}, dz={diff_z:.2e}, dR={diff_r:.2e}")
    assert diff_r < 1e-5, f"Radius difference {diff_r} exceeds tolerance!"
    print("SUCCESS: Exact reproduction of existing BitVF TOUCH catalogue verified!\n")
    return True


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--sample', type=str, default='100P', help='100P/75P/50P/30P, all, or any halos_<sample>_xyz file in data/halos/$HALO_SUBDIR')
    parser.add_argument('--finder', type=str, default='versus', choices=['versus', 'bitvf'])
    parser.add_argument('--test-bitvf', action='store_true', help='Run verification test on BitVF centres')
    args = parser.parse_args()

    if args.test_bitvf:
        test_bitvf_reproduction(args.sample if args.sample != 'all' else '100P')
    elif args.sample == 'all':
        for s in ['100P', '75P', '50P', '30P']:
            clean_catalogue(s, args.finder)
    else:
        clean_catalogue(args.sample, args.finder)
