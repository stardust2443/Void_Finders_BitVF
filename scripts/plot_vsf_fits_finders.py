#!/usr/bin/env python3
"""
plot_vsf_fits_finders.py  (2026-11-18)
Measured VSF of every catalogue that PASSES the R_min rule (rmin_scan_all.py output) with the Vdn model at the
calibrated F (Aletheia cosmology), one figure per finder, one panel per sample, standardised pulls below.
Plotting conventions (docs/methods.md): points with error bars, no connecting lines; model as a continuous line on
a dense grid; pulls (d - m)/sigma_JK with +-1 and +-2 sigma bands; log-axis lower errors clipped; ylim(2e-9, 2e-5).
Points below R_min are drawn open (not fitted). Model evaluated with the glitch guard (median of F, F +- 2e-4).

  VOID_BINNING=half_jk125 python scripts/plot_vsf_fits_finders.py --scan data/rmin_scan_half/rmin_scan.json
Output: plots/finder_comparison/vsf_fits_<finder>_<binning>.png
"""
import argparse, json, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FormatStrFormatter
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from voidpipe.cosmology import fiducial, halo_b_eff
from voidpipe.mcmc import load_halo, VdnModel

LABEL = {'bitvf': 'BitVF', 'revolver': 'REVOLVER', 'versus_harmonised': 'VERSUS (same cleaning)', 'vide': 'VIDE 2.0 (same cleaning)'}
DV = {'versus_native60': -0.8}


def guarded(model, f, F, r):
    m = [model(f['Omega_m'], f['sigma8'], F + d, r) for d in (-2e-4, 0.0, 2e-4)]
    m = [x for x in m if x is not None]
    return np.median(np.vstack(m), axis=0)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--scan', required=True)
    ap.add_argument('--out-dir', default=os.path.join(HERE, '..', 'plots', 'finder_comparison'))
    a = ap.parse_args(); os.makedirs(a.out_dir, exist_ok=True)
    f = fiducial(); binning = os.environ.get('VOID_BINNING', 'standard')
    res = [r for r in json.load(open(a.scan)) if r['selected']]
    for fd in dict.fromkeys(r['finder'] for r in res):
        rows = [r for r in res if r['finder'] == fd]
        n = len(rows); nc = min(n, 4); nr = int(np.ceil(n / nc))
        fig = plt.figure(figsize=(4.4 * nc, 5.2 * nr))
        # per row: VSF panel, pulls panel, spacer (keeps the next row's titles off this row's x labels)
        gs = fig.add_gridspec(3 * nr, nc, height_ratios=[3, 1, 0.55] * nr, hspace=0.05, wspace=0.30)
        for k, r in enumerate(rows):
            s, sel = r['sample'], r['selected']
            dv_all = load_halo(s, 'touch', 8.0, fd)                     # all bins with >= 20 voids
            fit = dv_all.r >= sel['rmin'] - 1e-6
            model = VdnModel(halo_b_eff(s), f, delta_v_NL=DV.get(fd))
            rr = np.geomspace(dv_all.r.min() * 0.95, dv_all.r.max() * 1.05, 200)
            ax = fig.add_subplot(gs[3 * (k // nc), k % nc]); axp = fig.add_subplot(gs[3 * (k // nc) + 1, k % nc], sharex=ax)
            y, e = dv_all.y, dv_all.sigma
            lo = np.minimum(e, y * 0.95)
            h1 = ax.errorbar(dv_all.r[fit], y[fit], yerr=[lo[fit], e[fit]], fmt='o', ms=4, color='C0', ls='none')
            h2 = ax.errorbar(dv_all.r[~fit], y[~fit], yerr=[lo[~fit], e[~fit]], fmt='o', ms=4, mfc='none', color='C0', ls='none', alpha=0.6)
            mline = guarded(model, f, sel['F'], rr)
            h3, = ax.plot(rr, mline, color='C3', lw=1.6)
            ax.set_xscale('log'); ax.set_yscale('log')
            # explicit limits from the data (never autoscaled; the fixed 2e-9..2e-5 range clipped the 100P points)
            ax.set_ylim(0.4 * y[fit].min(), 2.5 * y.max())
            ax.text(0.04, 0.05, f"F = {sel['F']:.3f} ± {sel['sigma']:.3f}\n" + r"$\chi^2/\nu$" + f" = {sel['chi2']:.1f}/{sel['nu']}",
                    transform=ax.transAxes, fontsize=8, va='bottom', ha='left',
                    bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='0.8', alpha=0.9))
            ax.axvline(sel['rmin'], color='grey', ls=':', lw=1)
            ax.set_title(f"{s}   (R_min = {sel['rmin']:.1f} " + r"$h^{-1}$Mpc)", fontsize=9.5, pad=4)
            if k % nc == 0:
                ax.set_ylabel(r'$dn/d\ln R\ [h^3\,{\rm Mpc}^{-3}]$')
            plt.setp(ax.get_xticklabels(), visible=False)
            pull = (y - guarded(model, f, sel['F'], dv_all.r)) / e
            axp.axhspan(-2, 2, color='0.92'); axp.axhspan(-1, 1, color='0.82'); axp.axhline(0, color='k', lw=0.8)
            axp.plot(dv_all.r[fit], pull[fit], 'o', ms=4, color='C0', ls='none')
            axp.plot(dv_all.r[~fit], pull[~fit], 'o', ms=4, mfc='none', color='C0', ls='none', alpha=0.6)
            axp.set_ylim(-4, 4); axp.set_xlabel(r'$R\ [h^{-1}{\rm Mpc}]$', fontsize=9)
            ticks = [t for t in (8, 10, 12, 15, 20, 25, 30, 40, 50) if rr.min() <= t <= rr.max()]
            axp.xaxis.set_major_locator(FixedLocator(ticks)); axp.xaxis.set_minor_locator(NullLocator())
            axp.xaxis.set_major_formatter(FormatStrFormatter('%g'))
            if k % nc == 0:
                axp.set_ylabel(r'$(d-m)/\sigma_{\rm JK}$')
        fig.legend([h1, h2, h3], ['measured, fitted (R ≥ R_min)', 'measured, below R_min (not fitted)', 'Vdn model at the calibrated F'],
                   loc='upper center', ncol=3, fontsize=9, frameon=False, bbox_to_anchor=(0.5, 0.975))
        fig.suptitle(f'{LABEL.get(fd, fd)}: measured VSF and calibrated Vdn model (Aletheia z = 0 haloes, bins {binning})',
                     fontsize=11, y=1.0)
        fn = os.path.join(a.out_dir, f'vsf_fits_{fd}_{binning}.png'); fig.savefig(fn, dpi=150, bbox_inches='tight'); plt.close(fig)
        print('written', fn)


if __name__ == '__main__':
    main()
