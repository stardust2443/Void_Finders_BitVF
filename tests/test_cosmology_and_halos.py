#!/usr/bin/env python3
"""
tests/test_cosmology_and_halos.py  (2026-11-08)

Guards the switch to the Aletheia fiducial cosmology and the halo-mass reader.
numpy only (no CBL / colossus). Run:
    python -m unittest tests/test_cosmology_and_halos.py -v
"""
import os
import re
import sys
import unittest

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from voidpipe.cosmology import fiducial          # noqa: E402
from voidpipe.halos import read_halos, PARTICLE_MASS  # noqa: E402

HALO_DIR = os.path.join(ROOT, 'AletheiaForArun', 'z0p00')   # raw Aletheia halo files (not distributed)
RHO_CRIT = 2.77536627e11   # h^2 Msun Mpc^-3


class TestFiducial(unittest.TestCase):

    def test_default_is_aletheia(self):
        old = os.environ.pop('VOID_FIDUCIAL', None)
        try:
            f = fiducial()
        finally:
            if old is not None:
                os.environ['VOID_FIDUCIAL'] = old
        self.assertEqual(f['name'], 'aletheia')
        self.assertAlmostEqual(f['Omega_m'], (0.02244 + 0.1206) / 0.67 ** 2, places=4)
        self.assertAlmostEqual(f['Omega_b'], 0.02244 / 0.67 ** 2, places=4)
        self.assertTrue(0.825 < f['sigma8'] < 0.831, f['sigma8'])   # sigma12 = 0.825 -> sigma8 ~ 0.828

    def test_particle_mass_implies_omega_m(self):
        """1500^3 particles in (1000 Mpc/h)^3 with the measured particle mass."""
        om = PARTICLE_MASS * 1500 ** 3 / (RHO_CRIT * 1000.0 ** 3)
        self.assertAlmostEqual(om, fiducial('aletheia')['Omega_m'], delta=0.002)
        self.assertGreater(abs(om - fiducial('planck18')['Omega_m']), 0.003)

    def test_production_scripts_do_not_hardcode_planck(self):
        scripts = sorted(f for f in os.listdir(os.path.join(ROOT, 'scripts')) if f.endswith('.py'))
        pat = re.compile(r'^(OMEGA_M(_TRUE)?|SIGMA8(_TRUE)?|H0|N_S|OMEGA_B|SCALAR_AMP)\s*=\s*[0-9]', re.M)
        for s in scripts:
            with open(os.path.join(ROOT, 'scripts', s)) as fh:
                self.assertIsNone(pat.search(fh.read()), f'{s} hard-codes a cosmological parameter')


class TestHaloMasses(unittest.TestCase):

    def test_merged_columns_parsed_exactly(self):
        """First 50k halos of 30P (merged vz/mass columns) vs the clean 7-column 100P file."""
        p100 = os.path.join(HALO_DIR, 'halos_100P_262e10.dat')
        p30 = os.path.join(HALO_DIR, 'halos_30P_78e10.dat')
        if not (os.path.exists(p100) and os.path.exists(p30)):
            self.skipTest('halo files not present')
        x1, m1, _ = read_halos(p100, 0.0, max_rows=400000)
        clean = {tuple(np.round(p, 4)): m for p, m in zip(x1, m1)}
        x3, m3, bad = read_halos(p30, 0.95 * 30 * PARTICLE_MASS, max_rows=50000)
        self.assertLessEqual(bad, 1)
        n = m3 / PARTICLE_MASS
        light = m3 < 100.5 * PARTICLE_MASS
        self.assertTrue(np.all(np.abs(n[light] - np.round(n[light])) < 0.02), 'light halo masses not integer particles')
        self.assertGreaterEqual(n.min(), 29.99)
        hits = [(clean[k], mm) for k, mm in ((tuple(np.round(p, 4)), mm) for p, mm in zip(x3, m3)) if k in clean]
        self.assertGreater(len(hits), 1000)
        ref, got = np.array(hits).T
        self.assertGreater(np.mean(np.isclose(ref, got, rtol=1e-9)), 0.99)


if __name__ == '__main__':
    unittest.main()


class TestLSS(unittest.TestCase):

    def test_reproduces_legacy_colossus_b_eff(self):
        """numpy EH98 + Tinker10 must reproduce the colossus value used in the thesis
        (100P, Planck18, masses*h: 1.0211) -- validates voidpipe.lss."""
        cache = os.path.join(ROOT, 'data', 'halos', 'masses', 'mass_100P.npy')
        if not os.path.exists(cache):
            self.skipTest('mass cache not built (run scripts/setup_aletheia_truth.py)')
        from voidpipe.lss import LinearPower, mean_bias
        lp = LinearPower(0.315, 0.0493, 0.6736, 0.9649, 0.811)
        self.assertAlmostEqual(mean_bias(np.load(cache) * 0.6736, lp), 1.0211, delta=0.003)

    def test_aletheia_sigma8(self):
        from voidpipe.lss import LinearPower
        lp = LinearPower(0.31865, 0.04999, 0.67, 0.97, 0.8)
        self.assertAlmostEqual(0.825 * lp.sigma(8.0) / lp.sigma(12.0 * 0.67), 0.8278, delta=0.0005)
