"""MCMC engine v2 for the void size function (2026-11-08).

Pieces:
  load_dm / load_halo   -> DataVector (data, covariance, Hartlap precision)
  VdnModel              -> CosmoBolognaLib Vdn prediction, same parametrisation as
                           the legacy runners (slope = 1, offset = b_void - b_eff)
  calibrate_bvoid       -> b_void at the fiducial cosmology (Delta chi2 = 1 interval)
  Posterior             -> flat priors on (Omega_m, sigma8) + calibrated/flat b_void prior
  run_sampler           -> emcee with checkpoints, auto-stop at N > 50 tau and
                           |dtau|/tau < 1 %, walkers started from the PRIOR (not at truth)

Convergence rule (one criterion, reported per chain): N_steps / tau_max >= 50 with tau
changing by < 1 % between checks; plus agreement between independent seeds (assess_run.py).
"""
import json
import os
import sys
import time
from dataclasses import dataclass, field

import numpy as np

from .config import load_config, get_geometry
from .cosmology import fiducial as _fiducial

_HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(_HERE, '..', '..'))


# --------------------------------------------------------------------- data
@dataclass
class DataVector:
    r: np.ndarray
    y: np.ndarray
    cov: np.ndarray
    n_jk: int
    label: str
    meta: dict = field(default_factory=dict)

    @property
    def p(self):
        return len(self.r)

    @property
    def hartlap(self):
        return (self.n_jk - self.p - 2.0) / (self.n_jk - 1.0)

    @property
    def inv_cov(self):
        return self.hartlap * np.linalg.inv(self.cov)

    @property
    def sigma(self):
        return np.sqrt(np.diag(self.cov))


def load_dm(frac, overlap='touch', rmin=None, cov_dir=None):
    """DM particle subsample of the 250 box (corrected V_eff = 210^3 products)."""
    import pandas as pd
    cfg = load_config()
    ov = {'touch': 'OV00', 'center': 'OV05'}[overlap]
    rmin = float(rmin if rmin is not None else cfg['dm_scale_cuts'][frac])
    cov_dir = cov_dir or os.path.join(REPO, 'data', 'cov_jk_64_v2')
    df = pd.read_csv(os.path.join(cov_dir, f'vsf_64jk_nrec50_{frac}_{ov}.dat'), sep='\t')
    m = df['r'].values >= rmin
    cov = np.load(os.path.join(cov_dir, f'cov_64jk_R{int(rmin)}_{frac}_{ov}.npy'))
    if cov.shape[0] != m.sum():
        raise ValueError(f'covariance has {cov.shape[0]} bins but data has {m.sum()} with R >= {rmin}')
    return DataVector(df['r'].values[m], df['vsf'].values[m], cov, 64, f'dm_{frac}_{overlap}_R{rmin:g}',
                      {'tracer': 'dm', 'sample': frac, 'overlap': overlap, 'rmin': rmin, 'cov_dir': cov_dir,
                       'counts': df['counts'].values[m].tolist() if 'counts' in df else None})


def load_halo(sample, criterion='touch', rmin=None, finder='bitvf'):
    """Aletheia halo voids (1000 box), 64-region jackknife covariance."""
    from .cosmology import halo_rmin
    rmin = float(rmin if rmin is not None else halo_rmin(sample, finder=finder))
    binning = os.environ.get('VOID_BINNING')          # e.g. 'half_jk125' (scripts/bin_cleaned_finders.py), 2026-11-18
    if binning and finder in ('bitvf', 'revolver', 'versus_harmonised', 'vide'):
        path = os.path.join(REPO, 'data', 'vsf_bins', binning, finder, f'cov_jk_halo_{sample}_{criterion}.npz')
    elif finder in ('bitvf', 'revolver'):
        sub = {'bitvf': os.environ.get('VOIDS_HALO_DIR', 'voids_halo'), 'revolver': 'voids_halo_revolver'}[finder]
        path = os.path.join(REPO, 'data', sub, 'cov', f'cov_jk_halo_{sample}_{criterion}.npz')
    elif finder in ('vide_native', 'versus_native60', 'bitvf_native', 'revolver_native'):   # native, no cleaning (17 Nov); scripts/native_finder_products.py
        sub = {'vide_native': 'vide_pipeline/data/native', 'versus_native60': 'versus_pipeline/data/native60',
               'bitvf_native': 'data/voids_halo_native', 'revolver_native': 'data/voids_halo_revolver_native'}[finder]
        path = os.path.join(REPO, sub, 'cov', f'cov_jk_halo_{sample}_native.npz')
    elif finder == 'versus_native_touch':   # VERSUS own radii (delta -0.8), TOUCH-cleaned, bins to R 60 (2026-11-17)
        path = os.path.join(REPO, 'versus_pipeline', 'data', 'native_touch', 'cov', f'cov_jk_halo_{sample}_{criterion}.npz')
    elif finder == 'vide':      # VIDE 2.0 centres through the REVOLVER cleaning (vide_pipeline/), 2026-11-15
        path = os.path.join(REPO, 'vide_pipeline', 'data', 'cov', f'cov_jk_halo_{sample}_{criterion}.npz')
    elif finder in ('versus_native', 'versus_harmonised'):      # VERSUS products (versus_pipeline/), TOUCH-cleaned for 'harmonised'
        path = os.path.join(REPO, 'versus_pipeline', 'data', 'cov', f'cov_jk_halo_versus_{sample}_{finder.split("_")[1]}.npz')
    else:
        raise ValueError(f'unknown finder {finder!r}')
    d = np.load(path)
    # bins used: R >= rmin and at least MIN_COUNT voids (default 20 since 2026-11-14, env VOID_MIN_COUNT) -- a fixed rule, so the
    # bin set no longer flips between runs when an edge bin holds 1-4 voids (2026-11-14; before: dn_dlnR > 0)
    min_count = int(os.environ.get('VOID_MIN_COUNT', '20'))
    # 1e-3 tolerance: an R_min written rounded (e.g. 19.2352 for the centre 19.23516) must not drop that bin (2026-11-20)
    m = (d['bin_centers'] >= rmin - 1e-3) & (d['counts'] >= min_count)
    if not m.any():
        raise ValueError(f'no bins with R >= {rmin:g} and >= {min_count} voids for {finder} {sample} ({path})')
    n_jk = int(d['n_jk']) if 'n_jk' in d.files else 64
    return DataVector(d['bin_centers'][m], d['dn_dlnR'][m], d['cov_full'][np.ix_(m, m)], n_jk,
                      f'halo_{finder}_{sample}_{criterion}_R{rmin:g}',
                      {'tracer': 'halo', 'finder': finder, 'sample': sample, 'overlap': criterion, 'rmin': rmin,
                       'counts': d['counts'][m].tolist()})


# -------------------------------------------------------------------- model
class VdnModel:
    """dn/dlnR from CosmoBolognaLib's Vdn size function.

    b_void enters exactly as in the legacy runners: size_function(..., b_eff, slope=1,
    offset=b_void-b_eff, delta_v_NL, ...), i.e. delta_NL,DM = delta_v_NL / b_void.
    b_void must exceed |delta_v_NL| (0.79), otherwise delta_NL,DM < -1 and CBL aborts.
    """

    def __init__(self, b_eff, fid=None, delta_v_NL=None, pk_method='EisensteinHu'):
        cfg = load_config()
        self.pk_method = pk_method       # 'EisensteinHu' (fast, default) or 'CAMB' (slow: external call per cosmology)
        self.fid = fid or _fiducial()
        self.b_eff = float(b_eff)
        if abs(self.b_eff - 1.0) < 1e-12:
            self.b_eff = 1.0001          # CBL silently ignores the barrier parameters when b_eff == 1
        self.delta_v_NL = float(delta_v_NL if delta_v_NL is not None else cfg['void_model']['delta_v_NL'])
        self.bmin = abs(self.delta_v_NL) + 1e-3
        self._cbl = None
        self.use_vector = None if os.environ.get('VOID_CBL_SCALAR') != '1' else False   # decided on first call
        self.vector_check = None

    def _lib(self):
        if self._cbl is None:
            home = os.environ['CBL_HOME']          # path to a CosmoBolognaLib build (see docs/reproducing.md)
            pydir = os.path.join(home, 'Python')
            if pydir not in sys.path:          # unpickled per task in a pool: do not grow sys.path
                sys.path.insert(0, pydir)
            os.environ.setdefault('DYLD_LIBRARY_PATH', home)
            import CosmoBolognaLib as cbl
            self._cbl = cbl
        return self._cbl

    def _scalar(self, sf, b_void, dc, r):
        out = np.empty(len(r))
        for j, rv in enumerate(r):
            out[j] = sf.size_function(float(rv), 0.0, 'Vdn', self.b_eff, 1.0, float(b_void) - self.b_eff,
                                      self.delta_v_NL, dc, self.pk_method)
        return out

    def _vector(self, sf, b_void, dc, r):
        # CBL's vector overload builds the EH98 P(k) interpolator ONCE for all radii
        # (the scalar overload rebuilds it per radius); formulas are otherwise identical.
        return np.asarray(sf.size_function([float(x) for x in r], 0.0, 'Vdn', self.b_eff, 1.0,
                                           float(b_void) - self.b_eff, self.delta_v_NL, dc, self.pk_method), float)

    def _check_vector(self, sf, b_void, dc, r):
        """Use the vector call only if it reproduces the scalar call to 1e-10."""
        try:
            v = self._vector(sf, b_void, dc, r)
            sc = self._scalar(sf, b_void, dc, r)
            self.use_vector = bool(v.shape == sc.shape and np.allclose(v, sc, rtol=1e-10, atol=0))
            self.vector_check = {'max_rel_diff': float(np.max(np.abs(v / sc - 1))) if v.shape == sc.shape else None,
                                 'used': self.use_vector}
        except Exception as e:
            self.use_vector = False
            self.vector_check = {'error': f'{type(e).__name__}: {e}'[:200], 'used': False}

    def __call__(self, om, s8, b_void, r):
        if b_void <= self.bmin:
            return None
        cbl = self._lib()
        f = self.fid
        try:
            c = cbl.cosmology.LCDM(float(om), f['Omega_b'], 0.0, f['h'], f['A_s'], f['k_pivot'], f['n_s'], f['tau'], True)
            c.set_parameter('sigma8', float(s8))
            sf = cbl.cosmology.SizeFunction(c)
            dc = (c.delta_c if hasattr(c, 'delta_c') else c.deltac)(0.0)   # renamed delta_c in CBL master (2026-09)
            if self.use_vector is None:
                self._check_vector(sf, b_void, dc, r)
            out = self._vector(sf, b_void, dc, r) if self.use_vector else self._scalar(sf, b_void, dc, r)
            if out.shape != (len(r),) or not np.all(np.isfinite(out)) or np.any(out <= 0):
                return None
            return out
        except Exception as e:
            if not getattr(self, '_warned', False):     # report the first failure instead of failing silently
                self._warned = True
                print(f'WARNING VdnModel: model evaluation failed ({type(e).__name__}: {e}); '
                      f'returning None (further failures not reported)', file=sys.stderr, flush=True)
            return None

    def __getstate__(self):          # picklable for multiprocessing
        s = self.__dict__.copy(); s['_cbl'] = None
        return s


GLITCH_GUARD = float(os.environ.get('VOID_GLITCH_GUARD', '2e-4'))   # step in b_void; 0 = off (see Posterior)


def chi2(dv, m):
    d = dv.y - m
    return float(d @ dv.inv_cov @ d)


def chi2_sf(x, nu):
    """Survival function of chi^2 (numpy only)."""
    from math import exp, lgamma, log
    a, xx = nu / 2.0, x / 2.0
    if xx <= 0:
        return 1.0
    if xx < a + 1:
        s = t = 1.0 / a
        for n in range(1, 500):
            t *= xx / (a + n); s += t
        return max(0.0, 1.0 - s * exp(-xx + a * log(xx) - lgamma(a)))
    b = xx + 1 - a; c = 1e300; d = 1.0 / b; h = d
    for i in range(1, 500):
        an = -i * (i - a); b += 2; d = 1.0 / (an * d + b); c = b + an / c; h *= d * c
    return exp(-xx + a * log(xx) - lgamma(a)) * h


def model_grid(model, f, b, r, tol=2e-3):
    """Model dn/dlnR on a b_void grid, with isolated glitches removed (2026-11-16).
    CBL's Vdn returns a wrong value at isolated b_void points (e.g. R = 27.46: 2.92e-7 instead of 8.09e-7 at
    b_void = 1.4800, +1.4 % at 1.4618; same in scalar and vector mode). The model is smooth and monotonic in b_void,
    so each point is replaced by the per-bin median of itself and its two grid neighbours: the identity for a
    monotonic sequence, the neighbours' value at a glitch. Returns (models [len(b), len(r)], NaN rows where the
    model is undefined; list of (b_void, radius) that were corrected by more than tol)."""
    M = np.full((len(b), len(r)), np.nan)
    for i, bv in enumerate(b):
        m = model(f['Omega_m'], f['sigma8'], bv, r)
        if m is not None:
            M[i] = m
    F = M.copy()
    for i in range(1, len(b) - 1):
        w = M[i - 1:i + 2]
        if np.all(np.isfinite(w)):
            F[i] = np.median(w, axis=0)
    with np.errstate(invalid='ignore', divide='ignore'):
        bad = np.argwhere(np.abs(F - M) > tol * np.abs(F))
    return F, [(float(b[i]), float(r[j])) for i, j in bad]


def calibrate_bvoid(dv, model, grid=(0.80, 1.80), step=0.0005):
    """Profile b_void at the fiducial cosmology; 68 % interval from Delta chi2 = 1."""
    f = model.fid
    lo = max(grid[0], model.bmin + 1e-3)
    b = np.arange(lo, grid[1] + step / 2, step)
    c2 = np.full(len(b), np.inf)
    M, glitches = model_grid(model, f, b, dv.r)
    for i in range(len(b)):
        if np.all(np.isfinite(M[i])):
            c2[i] = chi2(dv, M[i])
    if glitches:
        print(f'  note: {len(glitches)} isolated model glitch(es) removed, e.g. (b_void, R) = {glitches[:3]}')
    i0 = int(np.argmin(c2)); cmin = c2[i0]
    ok = c2 <= cmin + 1.0
    idx = np.where(ok)[0]
    lo_i, hi_i = idx.min(), idx.max()
    # linear interpolation of the Delta chi2 = 1 crossings
    def cross(i, j):
        if j < 0 or j >= len(b) or not np.isfinite(c2[j]):
            return b[i]
        return b[i] + (b[j] - b[i]) * (cmin + 1.0 - c2[i]) / (c2[j] - c2[i])
    blo, bhi = cross(lo_i, lo_i - 1), cross(hi_i, hi_i + 1)
    nu = dv.p - 1
    return {'b_void': float(b[i0]), 'sigma': float(0.5 * (bhi - blo)), 'interval': [float(blo), float(bhi)],
            'chi2': float(cmin), 'nu': nu, 'chi2_red': float(cmin / nu) if nu > 0 else None,
            'p_value': chi2_sf(cmin, nu) if nu > 0 else None,
            'at_grid_edge': bool(i0 in (0, len(b) - 1) or lo_i == 0 or hi_i == len(b) - 1),
            'grid': [float(lo), float(grid[1])], 'fiducial': f['name'], 'model_glitches': glitches}


# ---------------------------------------------------------------- posterior
class Posterior:
    """log p(Omega_m, sigma8, b_void | d) with flat cosmology priors and a b_void prior."""

    def __init__(self, dv, model, bounds, bvoid_prior=None):
        self.dv, self.model, self.bounds = dv, model, bounds
        self.bvoid_prior = bvoid_prior        # None (flat) or (mu, sigma)
        self.names = ['Omega_m', 'sigma8', 'b_void']

    def log_prior(self, th):
        for v, (lo, hi) in zip(th, self.bounds):
            if not (lo <= v <= hi):
                return -np.inf
        if self.bvoid_prior is not None:
            mu, sg = self.bvoid_prior
            return -0.5 * ((th[2] - mu) / sg) ** 2
        return 0.0

    def __call__(self, th):
        lp = self.log_prior(th)
        if not np.isfinite(lp):
            return -np.inf, np.nan
        m = self.model(th[0], th[1], th[2], self.dv.r)
        if m is None:
            return -np.inf, np.nan
        if GLITCH_GUARD > 0:
            # 2026-11-18: CBL's Vdn returns wrong values at isolated b_void points (5-14 per 1600-point grid in the
            # R_min scan, i.e. common). Per-bin median of the model at b and b +- h: identical for a smooth model,
            # removes an isolated glitch at b. Costs 3 model calls. Disable with VOID_GLITCH_GUARD=0.
            mm = [self.model(th[0], th[1], th[2] + d, self.dv.r) for d in (-GLITCH_GUARD, GLITCH_GUARD)]
            if all(x is not None for x in mm):
                m = np.median(np.vstack([mm[0], m, mm[1]]), axis=0)
        c2 = chi2(self.dv, m)
        return lp - 0.5 * c2, c2

    def draw_from_prior(self, n, rng):
        """Initial walkers drawn from the prior (finite posterior required)."""
        pts = []
        tries = 0
        while len(pts) < n:
            tries += 1
            if tries > 200 * n:
                raise RuntimeError('could not find enough prior draws with finite posterior')
            th = np.array([rng.uniform(lo, hi) for lo, hi in self.bounds])
            if self.bvoid_prior is not None:
                mu, sg = self.bvoid_prior
                th[2] = np.clip(rng.normal(mu, sg), *self.bounds[2])
            if np.isfinite(self(th)[0]):
                pts.append(th)
        return np.array(pts)


# ------------------------------------------------------------------ sampler
def _moves(kind):
    import emcee
    if kind == 'stretch':
        return None
    if kind == 'de':
        return [(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)]
    raise ValueError(kind)


def run_sampler(post, out_path, nwalkers=64, seed=0, max_steps=50000, check_every=500,
                min_n_over_tau=50.0, tau_rtol=0.01, moves='stretch', ncores=1, log=print):
    """Run emcee until N/tau_max >= min_n_over_tau and tau is stable to tau_rtol.

    Checkpoints to out_path (.h5 via emcee HDFBackend if h5py is available, else .npz)
    and resumes automatically if the file already exists.
    """
    import emcee
    rng = np.random.default_rng(seed)
    ndim = 3
    backend, use_h5 = None, False
    try:
        import h5py  # noqa: F401
        use_h5 = True
    except ImportError:
        pass
    if use_h5:
        backend = emcee.backends.HDFBackend(out_path + '.h5')
        if os.path.exists(out_path + '.h5') and backend.iteration > 0:
            start = backend.get_last_sample()            # resume a checkpointed run
            log(f'  resuming from iteration {backend.iteration}')
        else:
            backend.reset(nwalkers, ndim)
            start = post.draw_from_prior(nwalkers, rng)
    else:
        backend = None
        start = post.draw_from_prior(nwalkers, rng)

    pool = None
    if ncores > 1:
        from multiprocessing import get_context
        pool = get_context('fork' if sys.platform != 'win32' else 'spawn').Pool(ncores)
    sampler = emcee.EnsembleSampler(nwalkers, ndim, post, backend=backend, pool=pool,
                                    moves=_moves(moves), blobs_dtype=[('chi2', float)])
    np.random.seed(seed)  # emcee draws proposals from numpy's global RNG
    old_tau, converged, history = np.inf, False, []
    t0 = time.time()
    try:
        for _ in sampler.sample(start, iterations=max_steps - (backend.iteration if use_h5 else 0), progress=False):
            it = sampler.iteration
            if it % check_every:
                continue
            tau = sampler.get_autocorr_time(tol=0)
            ntau = it / np.max(tau)
            dtau = np.max(np.abs(old_tau - tau) / tau)
            acc = float(np.mean(sampler.acceptance_fraction))
            history.append({'iteration': int(it), 'tau': tau.tolist(), 'n_over_tau': float(ntau),
                            'dtau_rel': float(dtau) if np.isfinite(dtau) else None, 'acceptance': acc,
                            'elapsed_s': round(time.time() - t0, 1)})
            log(f'  it={it:6d}  tau={np.round(tau, 1)}  N/tau={ntau:6.1f}  dtau={dtau:.3f}  acc={acc:.2f}')
            if not use_h5:
                np.savez(out_path + '.npz', chain=sampler.get_chain(), log_prob=sampler.get_log_prob(),
                         blobs=sampler.get_blobs()['chi2'])
            if ntau >= min_n_over_tau and dtau < tau_rtol:
                converged = True
                break
            old_tau = tau
    finally:
        if pool is not None:
            pool.close()
    if not use_h5:
        np.savez(out_path + '.npz', chain=sampler.get_chain(), log_prob=sampler.get_log_prob(),
                 blobs=sampler.get_blobs()['chi2'])
    return {'converged': converged, 'iterations': int(sampler.iteration), 'history': history,
            'storage': out_path + ('.h5' if use_h5 else '.npz'), 'nwalkers': nwalkers, 'seed': seed,
            'moves': moves, 'acceptance': float(np.mean(sampler.acceptance_fraction)),
            'wall_time_s': round(time.time() - t0, 1)}


def load_chain(storage):
    """Return (chain [nsteps, nwalkers, ndim], log_prob [nsteps, nwalkers], chi2 or None)."""
    if storage.endswith('.h5'):
        import emcee
        b = emcee.backends.HDFBackend(storage, read_only=True)
        bl = b.get_blobs()
        return b.get_chain(), b.get_log_prob(), (bl['chi2'] if bl is not None and bl.dtype.names else bl)
    d = np.load(storage)
    return d['chain'], d['log_prob'], d['blobs'] if 'blobs' in d else None
