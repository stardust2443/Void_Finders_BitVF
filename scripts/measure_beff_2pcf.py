#!/usr/bin/env python3
"""
Effective bias of the Aletheia z=0 halo samples from the 2PCF: b_eff = sqrt(xi_hh / xi_lin) on large scales.

xi_hh: CIC density on an N^3 grid (periodic 1000 h^-1 Mpc box), P(k) with CIC deconvolution and shot-noise
subtraction (Jing 2005 form), inverse FFT -> xi on the grid, averaged in radial bins. xi_lin: the linear P(k)
(EH98, n_s and sigma_8 from the Aletheia fiducial) put through the SAME grid, transform and binning, so the
grid effects cancel in the ratio. b_eff = sqrt(sum xi_hh / sum xi_lin) over [rmin, rmax].
Errors: the 8 octants (500 h^-1 Mpc, zero-padded, xi = IFFT|F(dW)|^2 / IFFT|F(W)|^2), sigma = std/sqrt(8).
Also reports the Fourier-space estimate b_P = sqrt(<P_hh/P_lin>) for k in [kmin, kmax] and the Tinker10 value.

Usage (Mac): python scripts/measure_beff_2pcf.py [--samples 100P 75P 50P 30P] [--ngrid 512] [--rmin 25 --rmax 60]
"""
import argparse, json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from voidpipe.cosmology import fiducial
from voidpipe.lss import LinearPower

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
L = 1000.0


def cic(xyz, n, box, origin=0.0):
    """CIC mass assignment (periodic in a grid of n cells over 'box'); returns counts per cell."""
    d = box / n
    g = (xyz - origin) / d - 0.5
    i0 = np.floor(g).astype(np.int64); f = g - i0
    out = np.zeros(n ** 3)
    for dx in (0, 1):
        wx = f[:, 0] if dx else 1 - f[:, 0]; ix = (i0[:, 0] + dx) % n
        for dy in (0, 1):
            wy = f[:, 1] if dy else 1 - f[:, 1]; iy = (i0[:, 1] + dy) % n
            for dz in (0, 1):
                wz = f[:, 2] if dz else 1 - f[:, 2]; iz = (i0[:, 2] + dz) % n
                out += np.bincount((ix * n + iy) * n + iz, weights=wx * wy * wz, minlength=n ** 3)
    return out.reshape(n, n, n)


def kgrid(n, d):
    k1 = 2 * np.pi * np.fft.fftfreq(n, d=d); kz = 2 * np.pi * np.fft.rfftfreq(n, d=d)
    return k1[:, None, None], k1[None, :, None], kz[None, None, :]


def rbins_of_grid(n, d, edges):
    i = np.arange(n); di = np.minimum(i, n - i) * d
    r = np.sqrt(di[:, None, None] ** 2 + di[None, :, None] ** 2 + di[None, None, :] ** 2)
    idx = np.digitize(r, edges) - 1
    return idx


def binned(field, idx, nb):
    ok = (idx >= 0) & (idx < nb)
    s = np.bincount(idx[ok], weights=field[ok], minlength=nb)
    c = np.bincount(idx[ok], minlength=nb)
    return s / np.maximum(c, 1)


def plin_on_grid(lp, kx, ky, kz):
    k = np.sqrt(kx ** 2 + ky ** 2 + kz ** 2)
    out = np.zeros_like(k)
    m = k > 0
    out[m] = np.exp(np.interp(np.log(k[m]), lp.lnk, np.log(lp._norm * lp._p)))
    return out, k


def xi_full(xyz, n, lp, edges):
    d = L / n
    nbar = len(xyz) / L ** 3
    delta = cic(xyz, n, L) / (len(xyz) / n ** 3) - 1.0
    dk = np.fft.rfftn(delta); del delta
    kx, ky, kz = kgrid(n, d)
    sx, sy, sz = [np.sin(k * d / 2) for k in (kx, ky, kz)]
    W2 = np.sinc(kx * d / (2 * np.pi)) ** 4 * np.sinc(ky * d / (2 * np.pi)) ** 4 * np.sinc(kz * d / (2 * np.pi)) ** 4
    C1 = (1 - 2 / 3 * sx ** 2) * (1 - 2 / 3 * sy ** 2) * (1 - 2 / 3 * sz ** 2)
    P = (np.abs(dk) ** 2 * L ** 3 / n ** 6 - C1 / nbar) / W2; del dk
    P[0, 0, 0] = 0.0
    PL, kk = plin_on_grid(lp, kx, ky, kz)
    idx = rbins_of_grid(n, d, edges); nb = len(edges) - 1
    xi_h = binned(np.fft.irfftn(P, s=(n, n, n), axes=(0, 1, 2)) * n ** 3 / L ** 3, idx, nb)
    xi_l = binned(np.fft.irfftn(PL, s=(n, n, n), axes=(0, 1, 2)) * n ** 3 / L ** 3, idx, nb)
    return xi_h, xi_l, P, PL, kk


def xi_octant(xyz, o, n_oct, edges):
    """xi in one octant via zero-padded FFT: xi = IFFT|F(delta W)|^2 / IFFT|F(W)|^2."""
    half = L / 2; lo = np.array([(o >> 2) & 1, (o >> 1) & 1, o & 1]) * half
    sel = np.all((xyz >= lo) & (xyz < lo + half), axis=1); p = xyz[sel]
    n2 = 2 * n_oct; d = half / n_oct
    cnt = np.zeros((n2, n2, n2)); cnt[:n_oct, :n_oct, :n_oct] = cic(p, n_oct, half, origin=lo)
    W = np.zeros_like(cnt); W[:n_oct, :n_oct, :n_oct] = 1.0
    dW = np.where(W > 0, cnt / (len(p) / n_oct ** 3) - 1.0, 0.0); del cnt
    num = np.fft.irfftn(np.abs(np.fft.rfftn(dW)) ** 2, s=dW.shape, axes=(0, 1, 2)); del dW
    den = np.fft.irfftn(np.abs(np.fft.rfftn(W)) ** 2, s=W.shape, axes=(0, 1, 2))
    idx = rbins_of_grid(n2, d, edges); nb = len(edges) - 1
    return binned(num, idx, nb) / np.maximum(binned(den, idx, nb), 1e-30)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--samples', nargs='+', default=['100P', '75P', '50P', '30P'])
    ap.add_argument('--ngrid', type=int, default=512)
    ap.add_argument('--dir', default='z0p00', help='subdirectory of data/halos (e.g. z0p00_bins)')
    ap.add_argument('--out', default=None)
    ap.add_argument('--rmin', type=float, default=25.0); ap.add_argument('--rmax', type=float, default=60.0)
    ap.add_argument('--kmin', type=float, default=0.02); ap.add_argument('--kmax', type=float, default=0.08)
    a = ap.parse_args()
    f = fiducial()
    lp = LinearPower(f['Omega_m'], f['Omega_b'], f['h'], f['n_s'], f['sigma8'])
    tink = json.load(open(os.path.join(ROOT, 'configs', 'aletheia_derived.json')))['b_eff']['tinker10']
    tink = {s: tink.get(s, float('nan')) for s in a.samples}
    edges = np.arange(10.0, 90.0 + 1e-9, 5.0); rc = 0.5 * (edges[1:] + edges[:-1])
    use = (rc >= a.rmin) & (rc <= a.rmax)
    print(f"fiducial: Om={f['Omega_m']}, s8={f['sigma8']}, n_s={f['n_s']}; grid {a.ngrid}^3; fit {a.rmin}-{a.rmax} h^-1 Mpc")
    out = {}
    for s in a.samples:
        t0 = time.time()
        xyz = np.load(os.path.join(ROOT, 'data', 'halos', a.dir, f'halos_{s}_xyz.npy')).astype(np.float64)
        xi_h, xi_l, P, PL, kk = xi_full(xyz, a.ngrid, lp, edges)
        b_r = np.sqrt(np.clip(xi_h / xi_l, 0, None))
        b_xi = np.sqrt(xi_h[use].sum() / xi_l[use].sum())
        mk = (kk > a.kmin) & (kk < a.kmax)
        b_p = np.sqrt(np.mean(P[mk] / PL[mk])); del P, PL, kk
        # octant errors, with the linear xi computed through the same padded geometry is not needed:
        # the octant estimate uses the full-box xi_lin for the ratio (same bins)
        b_oct = []
        for o in range(8):
            xo = xi_octant(xyz, o, a.ngrid // 2, edges)
            b_oct.append(np.sqrt(max(xo[use].sum() / xi_l[use].sum(), 0)))
        b_oct = np.array(b_oct); err = b_oct.std(ddof=1) / np.sqrt(8)
        out[s] = {'n_halo': int(len(xyz)), 'b_eff_xi': float(b_xi), 'b_eff_xi_err': float(err),
                  'b_eff_P': float(b_p), 'b_eff_tinker10': float(tink[s]), 'b_of_r': dict(zip([float(x) for x in rc], [float(x) for x in b_r])),
                  'b_octants': b_oct.tolist(), 'fit_range': [a.rmin, a.rmax], 'k_range': [a.kmin, a.kmax]}
        print(f"{s}: N={len(xyz):>8}  b_xi = {b_xi:.4f} +- {err:.4f}   b_P = {b_p:.4f}   Tinker10 = {tink[s]:.4f}   "
              f"(xi/Tinker = {b_xi / tink[s]:.3f})   b(r) 20-70: {np.round(b_r[(rc>=20)&(rc<=70)], 3)}   [{time.time()-t0:.0f}s]")
    fn = a.out or os.path.join(ROOT, 'data', 'halos', 'beff_2pcf_z0.json')
    json.dump({'fiducial': {k: f[k] for k in ('Omega_m', 'sigma8', 'n_s')}, 'ngrid': a.ngrid, 'samples': out}, open(fn, 'w'), indent=2)
    print('written', fn)


if __name__ == '__main__':
    main()
