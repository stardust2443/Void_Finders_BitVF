#!/usr/bin/env python3
"""
reader_versus.py

Reader and validator for VERSUS void catalogues.
Extracts positions, radii, and validates histogram counts against VERSUS summary.
"""

import os
import sys
import json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_RAW = os.path.abspath(os.path.join(HERE, '..', 'data', 'raw'))


def read_versus_voids(sample='100P', raw_dir=DATA_RAW):
    """Load VERSUS raw voids from .npz (or fallback .csv).
    
    Returns:
        coords: (N, 3) float ndarray
        radii: (N,) float ndarray
        meta: dict with metadata and summary
    """
    npz_path = os.path.join(raw_dir, f"voids_raw_versus_{sample}.npz")
    json_path = os.path.join(raw_dir, f"versus_summary_{sample}.json")
    
    if os.path.exists(npz_path):
        data = np.load(npz_path)
        coords = data['position']
        radii = data['radius']
        input_radii = data['input_radii']
        counts = data['counts']
        void_id = data['void_id']
    else:
        csv_path = os.path.join(raw_dir, f"voids_raw_versus_{sample}.csv")
        if not os.path.exists(csv_path):
            raise FileNotFoundError(f"Neither {npz_path} nor {csv_path} found.")
        df = pd.read_csv(csv_path)
        coords = df[['x', 'y', 'z']].values
        radii = df['radius'].values
        input_radii = None
        counts = None
        void_id = df['id'].values if 'id' in df else None

    summary = {}
    if os.path.exists(json_path):
        with open(json_path) as f:
            summary = json.load(f)

    meta = {
        'sample': sample,
        'n_voids': len(radii),
        'input_radii': input_radii,
        'counts': counts,
        'void_id': void_id,
        'summary': summary
    }
    return coords, radii, meta


def validate_versus_reader(sample='100P', raw_dir=DATA_RAW):
    """Verify that reader reproduced VERSUS's own summary numbers."""
    coords, radii, meta = read_versus_voids(sample, raw_dir)
    summary = meta['summary']
    if not summary:
        print(f"Warning: No summary JSON found for {sample} to compare.")
        return True

    print(f"Validating VERSUS reader against summary for {sample}...")
    assert len(coords) == summary['total_voids'], (
        f"Mismatch in total void count: {len(coords)} vs {summary['total_voids']}"
    )
    assert len(radii) == summary['total_voids'], (
        f"Mismatch in radius count: {len(radii)} vs {summary['total_voids']}"
    )

    if meta['input_radii'] is not None and meta['counts'] is not None:
        input_r = meta['input_radii']
        # Histogram radii with VERSUS binning convention:
        # np.histogram(radius, bins=np.insert(Radii, 0, np.inf)[::-1])[0][::-1]
        hist_bins = np.insert(input_r, 0, np.inf)[::-1]
        recomputed_counts = np.histogram(radii, bins=hist_bins)[0][::-1]
        np.testing.assert_array_equal(
            recomputed_counts, meta['counts'],
            err_msg="Recomputed histogram counts do not match VERSUS counts array!"
        )
        print("  Counts array verification: EXACT MATCH!")

    print(f"  Total voids: {len(radii)} (min R={radii.min():.2f}, max R={radii.max():.2f} h^-1 Mpc)")
    print("Reader validation PASSED successfully.\n")
    return True


if __name__ == '__main__':
    sample = sys.argv[1] if len(sys.argv) > 1 else '100P'
    validate_versus_reader(sample)
