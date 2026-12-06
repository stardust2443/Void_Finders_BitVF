"""Linear large-scale-structure quantities in plain numpy (no colossus needed).

Reproduces colossus' defaults used by the legacy scripts:
  - power spectrum: Eisenstein & Hu (1998) transfer function with BAO wiggles
    (colossus 'eisenstein98'), P(k) ~ k^n_s T(k)^2 normalised to sigma8;
  - sigma(R): real-space top-hat filter;
  - peak height nu = delta_c / sigma(M), delta_c = 1.68647;
  - halo bias: Tinker et al. 2010 and Sheth, Mo & Tormen 2001 ('sheth01'),
    for a spherical-overdensity mass definition Delta x rho_mean (200m = M200b).
Units: k in h/Mpc, R in Mpc/h, M in Msun/h.
"""
import numpy as np

_trapz = getattr(np, 'trapezoid', None) or np.trapz   # numpy < 2 has only trapz
RHO_CRIT = 2.77536627e11          # h^2 Msun / Mpc^3
DELTA_C = 1.68647
T_CMB = 2.7255


def transfer_eh98(k_hmpc, Om, Ob, h, Tcmb=T_CMB):
    """EH98 transfer function with baryon wiggles; k in h/Mpc."""
    k = k_hmpc * h                                    # 1/Mpc
    omh2, obh2 = Om * h * h, Ob * h * h
    fb = obh2 / omh2; fc = 1.0 - fb
    th = Tcmb / 2.7
    zeq = 2.5e4 * omh2 * th ** -4
    keq = 7.46e-2 * omh2 * th ** -2
    b1 = 0.313 * omh2 ** -0.419 * (1 + 0.607 * omh2 ** 0.674)
    b2 = 0.238 * omh2 ** 0.223
    zd = 1291 * omh2 ** 0.251 / (1 + 0.659 * omh2 ** 0.828) * (1 + b1 * obh2 ** b2)
    R = lambda z: 31.5 * obh2 * th ** -4 * (1000.0 / z)
    Rd, Req = R(zd), R(zeq)
    s = 2 / (3 * keq) * np.sqrt(6 / Req) * np.log((np.sqrt(1 + Rd) + np.sqrt(Rd + Req)) / (1 + np.sqrt(Req)))
    ksilk = 1.6 * obh2 ** 0.52 * omh2 ** 0.73 * (1 + (10.4 * omh2) ** -0.95)
    q = k / (13.41 * keq)
    a1 = (46.9 * omh2) ** 0.670 * (1 + (32.1 * omh2) ** -0.532)
    a2 = (12.0 * omh2) ** 0.424 * (1 + (45.0 * omh2) ** -0.582)
    ac = a1 ** (-fb) * a2 ** (-fb ** 3)
    bb1 = 0.944 / (1 + (458 * omh2) ** -0.708)
    bb2 = (0.395 * omh2) ** -0.0266
    bc = 1 / (1 + bb1 * (fc ** bb2 - 1))

    def T0(a, b):
        C = 14.2 / a + 386 / (1 + 69.9 * q ** 1.08)
        L = np.log(np.e + 1.8 * b * q)
        return L / (L + C * q * q)
    f = 1 / (1 + (k * s / 5.4) ** 4)
    Tc = f * T0(1, bc) + (1 - f) * T0(ac, bc)
    y = (1 + zeq) / (1 + zd)
    G = y * (-6 * np.sqrt(1 + y) + (2 + 3 * y) * np.log((np.sqrt(1 + y) + 1) / (np.sqrt(1 + y) - 1)))
    ab = 2.07 * keq * s * (1 + Rd) ** -0.75 * G
    bnode = 8.41 * omh2 ** 0.435
    bbt = 0.5 + fb + (3 - 2 * fb) * np.sqrt((17.2 * omh2) ** 2 + 1)
    st = s / (1 + (bnode / (k * s)) ** 3) ** (1 / 3)
    Tb = (T0(1, 1) / (1 + (k * s / 5.2) ** 2) + ab / (1 + (bbt / (k * s)) ** 3) * np.exp(-(k / ksilk) ** 1.4)) * np.sinc(k * st / np.pi)
    return fb * Tb + fc * Tc


class LinearPower:
    def __init__(self, Om, Ob, h, ns, sigma8, kmin=1e-5, kmax=1e3, nk=40000):
        self.Om, self.h = Om, h
        self.lnk = np.linspace(np.log(kmin), np.log(kmax), nk)
        k = np.exp(self.lnk)
        p = k ** ns * transfer_eh98(k, Om, Ob, h) ** 2
        self._p = p
        self._norm = 1.0
        self._norm = (sigma8 / self.sigma(8.0)) ** 2

    def sigma(self, R):
        R = np.atleast_1d(np.asarray(R, float))
        k = np.exp(self.lnk)
        out = np.empty(len(R))
        for i, r in enumerate(R):
            x = k * r
            W = np.where(x < 1e-3, 1 - x * x / 10, 3 * (np.sin(x) - x * np.cos(x)) / np.where(x < 1e-3, 1, x) ** 3)
            out[i] = np.sqrt(self._norm * _trapz(k ** 3 * self._p * W * W, self.lnk) / (2 * np.pi ** 2))
        return out if out.size > 1 else out[0]

    def R_of_M(self, M):
        return (3 * np.asarray(M, float) / (4 * np.pi * self.Om * RHO_CRIT)) ** (1 / 3)

    def nu(self, M):
        return DELTA_C / self.sigma(self.R_of_M(M))


def bias_tinker10(nu, Delta=200.0):
    """Tinker et al. 2010, eq. 6 + Table 2; Delta relative to the mean density."""
    y = np.log10(Delta)
    A = 1.0 + 0.24 * y * np.exp(-(4 / y) ** 4)
    a = 0.44 * y - 0.88
    B, b = 0.183, 1.5
    C = 0.019 + 0.107 * y + 0.19 * np.exp(-(4 / y) ** 4)
    c = 2.4
    return 1 - A * nu ** a / (nu ** a + DELTA_C ** a) + B * nu ** b + C * nu ** c


def bias_sheth01(nu):
    """Sheth, Mo & Tormen 2001, eq. 8 (a = 0.707, b = 0.5, c = 0.6)."""
    a, b, c = 0.707, 0.5, 0.6
    anu2 = a * nu * nu
    return 1 + (np.sqrt(a) * anu2 + np.sqrt(a) * b * anu2 ** (1 - c)
                - anu2 ** c / (anu2 ** c + b * (1 - c) * (1 - c / 2))) / (np.sqrt(a) * DELTA_C)


def mean_bias(masses_h, lp, model='tinker10'):
    """Exact mean of b(M) over a halo sample (unique masses, weighted by count)."""
    u, cnt = np.unique(np.round(np.asarray(masses_h), -6), return_counts=True)
    # sigma(M) is smooth: evaluate on a log grid and interpolate
    lg = np.linspace(np.log10(u.min()) - 0.01, np.log10(u.max()) + 0.01, 400)
    nu_g = lp.nu(10 ** lg)
    nu = np.interp(np.log10(u), lg, nu_g)
    b = bias_tinker10(nu) if model == 'tinker10' else bias_sheth01(nu)
    return float(np.sum(b * cnt) / np.sum(cnt))
