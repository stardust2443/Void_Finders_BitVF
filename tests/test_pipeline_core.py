#!/usr/bin/env python3
"""
Unit tests of the pipeline pieces that need neither the Aletheia data nor CosmoBolognaLib:
geometry and effective volume, the Hartlap factor, the shared void cleaning (rescaling to
delta = -0.79 by counting tracers, largest-first TOUCH overlap removal), the discreteness floor
of that cleaning, and the VSF + jackknife binning. Synthetic Poisson catalogues only.

    python -m pytest -q tests
"""
import os
import sys

import numpy as np
import pytest
from scipy.spatial import cKDTree

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

import clean_voids_halo_revolver as cln                     # noqa: E402  shared cleaning (REVOLVER, VIDE, VERSUS, SIF)
import bin_cleaned_finders as binning                       # noqa: E402
from voidpipe.config import get_geometry, mps               # noqa: E402
from voidpipe.mcmc import DataVector                        # noqa: E402

BOX = cln.BOX
DELTA_TH = cln.DELTA_TH


def poisson_box(n_mean, seed=1, holes=()):
    """Uniform tracers in the periodic box, with empty spheres (centre, radius) carved out."""
    rng = np.random.default_rng(seed)
    n = rng.poisson(n_mean * BOX ** 3)
    x = rng.uniform(0.0, BOX, size=(n, 3))
    for c, r in holes:
        d = x - np.asarray(c)
        d -= BOX * np.round(d / BOX)
        x = x[np.linalg.norm(d, axis=1) >= r]
    return x


def periodic_dist(a, b):
    d = np.asarray(a) - np.asarray(b)
    d -= BOX * np.round(d / BOX)
    return np.linalg.norm(d, axis=-1)


# ------------------------------------------------------------------ geometry and statistics
def test_halo_geometry_effective_volume():
    g = get_geometry('halo1000')
    assert g.box_side == pytest.approx(1000.0)
    assert g.v_eff == pytest.approx(960.0 ** 3)          # 20 h^-1 Mpc border cut on void centres
    assert binning.V_EFF == pytest.approx(g.v_eff)


def test_mean_separation_of_100P():
    # 2,057,556 haloes in (1000 h^-1 Mpc)^3 -> MPS ~ 7.86 h^-1 Mpc (configs/aletheia_derived.json)
    assert mps(2057556, 1000.0 ** 3) == pytest.approx(7.8623, abs=1e-3)


def test_hartlap_factor():
    dv = DataVector(np.arange(8.0), np.ones(8), np.eye(8), n_jk=125, label='t')
    assert dv.hartlap == pytest.approx((125 - 8 - 2) / (125 - 1))
    assert np.allclose(dv.inv_cov, dv.hartlap * np.eye(8))


# ------------------------------------------------------------------ cleaning
def test_rescaling_recovers_planted_void():
    """An empty sphere of radius R0 in a Poisson field: the rescaled radius is where the counted
    contrast crosses -0.79, i.e. R ~ R0 / 0.79^(1/3) up to tracer discreteness."""
    nbar, r0, c = 2e-3, 25.0, np.array([500.0, 500.0, 500.0])
    x = poisson_box(nbar, seed=3, holes=[(c, r0)])
    tree = cKDTree(x, boxsize=BOX)
    r = cln.rescale_single_void((c, tree, x, len(x) / BOX ** 3, DELTA_TH, cln.R_MAX_PROBE))
    # Poisson outside the hole: N(<R) = nbar (V(R) - V(R0)), so delta(<R) = -V(R0)/V(R) = -0.79 at R0 / 0.79^(1/3)
    r_expect = r0 / (-DELTA_TH) ** (1.0 / 3.0)
    assert r == pytest.approx(r_expect, rel=0.06)
    # and the counted contrast inside the returned radius is at (or just below) the threshold
    n_in = np.sum(periodic_dist(x, c) < r)
    delta = n_in / (len(x) / BOX ** 3 * 4.0 / 3.0 * np.pi * r ** 3) - 1.0
    assert delta == pytest.approx(DELTA_TH, abs=0.06)


def test_discreteness_floor_of_the_cleaning():
    """With one tracer inside, delta = 1/(nbar V) - 1 <= -0.79 needs V >= 1/(0.21 nbar):
    no rescaled radius can be below R_floor = (3 / (4 pi 0.21 nbar))^(1/3) (about 1.04 MPS)."""
    nbar = 5e-4
    x = poisson_box(nbar, seed=5)
    tree = cKDTree(x, boxsize=BOX)
    rho = len(x) / BOX ** 3
    r_floor = (3.0 / (4.0 * np.pi * 0.21 * rho)) ** (1.0 / 3.0)
    assert r_floor / mps(len(x), BOX ** 3) == pytest.approx(1.04, abs=0.01)
    rng = np.random.default_rng(7)
    cand = rng.uniform(100, 900, size=(20000, 3))
    emptiest = cand[np.argsort(-tree.query(cand)[0])[:400]]      # void-like centres: far from any tracer
    radii = [cln.rescale_single_void((c, tree, x, rho, DELTA_TH, cln.R_MAX_PROBE)) for c in emptiest]
    radii = np.array([r for r in radii if r is not None])
    assert len(radii) > 20
    assert radii.min() >= r_floor * (1 - 1e-9)


def test_touch_removes_every_overlap_largest_first():
    rng = np.random.default_rng(11)
    xyz = rng.uniform(0, BOX, size=(3000, 3))
    xyz[:5] = [[1.0, 1.0, 1.0], [999.0, 1.0, 1.0], [500, 500, 500], [530, 500, 500], [700, 700, 700]]
    r = rng.uniform(5, 12, size=3000)            # random voids smaller than the five placed ones
    r[:5] = [30.0, 20.0, 40.0, 15.0, 45.0]
    keep = cln.remove_overlaps(xyz, r, criterion='touch')
    k = np.where(keep)[0]
    t = cKDTree(xyz[k], boxsize=BOX)
    for a, b in t.query_pairs(2 * r.max()):
        assert periodic_dist(xyz[k[a]], xyz[k[b]]) >= r[k[a]] + r[k[b]] - 1e-9
    assert keep[np.argmax(r)]                     # the largest void always survives
    assert keep[0] and not keep[1]                # periodic neighbours across the face: the smaller one goes
    assert keep[2] and not keep[3]


# ------------------------------------------------------------------ binning and jackknife
def test_vsf_binning_and_jackknife():
    rng = np.random.default_rng(13)
    n = 20000
    xyz = rng.uniform(20, 980, size=(n, 3))
    R = np.exp(rng.uniform(np.log(10), np.log(40), size=n))
    centres, edges, d = binning.bins(0.5)
    assert d == pytest.approx(0.5 * binning.DLNR0)
    p = binning.product(xyz, R, centres, edges, d, n_side=5)
    assert p['n_jk'] == 125
    assert np.array_equal(p['counts'], np.histogram(R, edges)[0])
    assert np.allclose(p['dn_dlnR'] * binning.V_EFF * d, p['counts'])
    cov = p['cov_full']
    assert np.allclose(cov, cov.T)
    assert np.linalg.eigvalsh(cov).min() > -1e-12 * np.abs(cov).max()
    # for a Poisson catalogue the jackknife error is close to the Poisson one in well-populated bins
    m = p['counts'] > 500
    ratio = p['sigma_jk'][m] / p['sigma_poisson'][m]
    assert 0.7 < np.median(ratio) < 1.3
