#!/usr/bin/env python3
"""npy_to_multidark.py  (2026-11-17)
Writes VIDE's multidark text input (5 header lines: L, Omega_m, h, z, N; then id x y z vx vy vz mass) from the
halo positions every other finder uses, data/halos/<dir>/halos_<sample>_xyz.npy. Velocities and masses are not
used in a real-space run (doPecVel = False) and are written as 0 / 1e12. Using the .npy (not the text-format halo files,
whose header line is glued to the first halo and whose vz/mass columns are merged on some lines) keeps VIDE on
exactly the same tracers as BitVF, REVOLVER and VERSUS.
  python npy_to_multidark.py <npy> <out.dat> 1000.0 0.3186 0.67 0.0"""
import sys, numpy as np
src, dst = sys.argv[1], sys.argv[2]
L, om, h, z = (float(a) for a in sys.argv[3:7])
x = np.load(src).astype(np.float64) % L
n = len(x)
print('rows:', n, ' pos min:', x.min(0), ' pos max:', x.max(0))
out = np.column_stack([np.arange(n), x, np.zeros((n, 3)), np.full(n, 1e12)])
with open(dst, 'w') as f:
    f.write(f'{L:.6f}\n{om}\n{h}\n{z}\n{n}\n')
    np.savetxt(f, out, fmt='%d %.6e %.6e %.6e %.1f %.1f %.1f %.6e')
