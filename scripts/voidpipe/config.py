"""Shared configuration: geometry, effective volume, bins, MPS.

All numbers come from configs/run_config.json. Stdlib + numpy only, so it
works in any environment (Mac, cluster, CI).
"""
import json
import os
from dataclasses import dataclass

import numpy as np

_REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
CONFIG_PATH = os.path.join(_REPO, 'configs', 'run_config.json')


def load_config(path=CONFIG_PATH):
    with open(path) as f:
        return json.load(f)


@dataclass(frozen=True)
class Geometry:
    """Cubic box with a border cut on void CENTRES.

    Void centres are kept if they lie >= border_pad from every face, so the
    volume in which centres can live -- the volume the VSF must be divided
    by -- is (box_side - 2*border_pad)^3.
    """
    box_lo: float
    box_side: float
    border_pad: float
    periodic: bool

    @property
    def box_hi(self):
        return self.box_lo + self.box_side

    @property
    def centre_lo(self):
        return self.box_lo + self.border_pad

    @property
    def centre_hi(self):
        return self.box_hi - self.border_pad

    @property
    def side_eff(self):
        return self.box_side - 2.0 * self.border_pad

    @property
    def v_box(self):
        return self.box_side ** 3

    @property
    def v_eff(self):
        return self.side_eff ** 3

    def inside_centre_region(self, xyz):
        xyz = np.asarray(xyz)
        return np.all((xyz >= self.centre_lo) & (xyz <= self.centre_hi), axis=1)

    def jk_region_ids(self, xyz, n_side):
        """Integer region id in [0, n_side^3) on the EFFECTIVE (centre) volume.

        Each region has volume v_eff / n_side^3, so every leave-one-out
        volume is exactly v_eff * (n^3 - 1) / n^3.
        """
        xyz = np.asarray(xyz)
        w = self.side_eff / n_side
        idx = np.clip(((xyz - self.centre_lo) / w).astype(int), 0, n_side - 1)
        return idx[:, 0] * n_side * n_side + idx[:, 1] * n_side + idx[:, 2]


def get_geometry(name, cfg=None, frac=None):
    """Geometry by name. For 'dm250', pass frac to get the exact frame that
    clean_voids_simple.py used for that subsample (see cleaning_box_lo)."""
    cfg = cfg or load_config()
    g = cfg['geometries'][name]
    box_lo = float(g['box_lo'])
    if frac is not None and 'cleaning_box_lo' in g:
        box_lo = float(g['cleaning_box_lo'][frac])
    return Geometry(box_lo, float(g['box_side']),
                    float(g['border_pad']), bool(g['periodic']))


def mps(n_tracers, volume):
    """Mean tracer separation (V / N)^(1/3), in the units of volume^(1/3)."""
    return (float(volume) / float(n_tracers)) ** (1.0 / 3.0)


def dm_mps(frac, cfg=None):
    """True mean particle separation of a DM subsample of the 250 box."""
    cfg = cfg or load_config()
    geom = get_geometry('dm250', cfg)
    return mps(cfg['tracers']['dm250'][frac], geom.v_box)


def vsf_bins(name='legacy_forarun', cfg=None):
    """Return (edges, centres, dlnR) for a named log binning."""
    cfg = cfg or load_config()
    c = np.asarray(cfg['binning'][name]['centres'], dtype=float)
    lc = np.log(c)
    dlnr = float(np.median(np.diff(lc)))
    edges = np.exp(np.append(lc - dlnr / 2.0, lc[-1] + dlnr / 2.0))
    return edges, c, dlnr
