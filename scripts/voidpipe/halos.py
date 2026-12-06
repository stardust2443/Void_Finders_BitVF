"""Robust reader for the Aletheia halo catalogues (AletheiaForArun/z0p00).

Format: x y z vx vy vz M200b, masses in h^-1 Msun, positions in h^-1 Mpc.
In the 75P/50P/30P files the vz and mass columns are printed with no
separator (e.g. '1828.85133700000000.0'), and vz has 1 OR 2 decimals, so a
fixed "2 decimals" split (analyze_halo_catalogs.py, prepare_clean_halo_catalogs.py)
mis-reads ~8% of masses by factors of 10-100. Here every candidate split is
tried; among splits giving a mass >= the catalogue threshold, the one closest
to an integer number of particles (M200b = N * m_p) is kept. Validated
against the clean 100P file (identical halos, 7-column format).
"""
import numpy as np


PARTICLE_MASS = 2.619234e10   # h^-1 Msun; masses are N * m_p (fitted on the clean 100P file)


def _integer_distance(m):
    n = m / PARTICLE_MASS
    return abs(n - round(n))


def _split_merged(token, m_min):
    """Split '<vz><mass>' (vz with 1 or 2 decimals). Among candidates with
    mass >= m_min, keep the one whose mass is closest to an integer number of
    particles (M200b = N m_p, rounded to 5 significant figures)."""
    dot = token.find('.')
    if dot < 0:
        return None
    cands = []
    for ndec in (2, 1):
        cut = dot + 1 + ndec
        vz_s, m_s = token[:cut], token[cut:]
        if not m_s or m_s[0] in '0.':
            continue
        try:
            vz, m = float(vz_s), float(m_s)
        except ValueError:
            continue
        if m_min <= m < 1e17:
            cands.append((_integer_distance(m), ndec != 2, vz, m))
    if not cands:
        return None
    cands.sort()
    return cands[0][2], cands[0][3]


def read_halos(path, m_min, max_rows=None):
    """Return (xyz [N,3], mass [N]) and the number of unparseable lines."""
    xyz, mass, bad = [], [], 0
    with open(path) as f:
        for i, line in enumerate(f):
            if max_rows is not None and i >= max_rows:
                break
            t = line.split()
            if len(t) == 7:
                try:
                    xyz.append((float(t[0]), float(t[1]), float(t[2]))); mass.append(float(t[6]))
                except ValueError:
                    bad += 1
            elif len(t) == 6:
                r = _split_merged(t[5], m_min)
                if r is None:
                    bad += 1; continue
                xyz.append((float(t[0]), float(t[1]), float(t[2]))); mass.append(r[1])
            else:
                bad += 1
    return np.array(xyz), np.array(mass), bad


def read_halo_sample(sample, data_dir):
    """Exact (xyz, mass) for an Aletheia halo sample ('100P', '75P', '50P', '30P').

    Halos with >= 101 particles are all present in the clean 7-column 100P file,
    so their masses are taken from it (matched on position). Only lighter halos
    use the merged-column parser, where the integer-particle test is unambiguous.
    Returns xyz, mass, and a dict of diagnostics.
    """
    import os
    files = {'100P': 'halos_100P_262e10.dat', '75P': 'halos_75P_196e10.dat',
             '50P': 'halos_50P_131e10.dat', '30P': 'halos_30P_78e10.dat'}
    thr = {'100P': 100, '75P': 75, '50P': 50, '30P': 30}[sample] * PARTICLE_MASS
    x100, m100, _ = read_halos(os.path.join(data_dir, files['100P']), 0.0)
    if sample == '100P':
        return x100, m100, {'n': len(m100), 'from_clean': len(m100), 'parsed': 0, 'unparsed_lines': 0}
    clean = {tuple(np.round(p, 4)): m for p, m in zip(x100, m100)}
    xyz, mass, bad = read_halos(os.path.join(data_dir, files[sample]), 0.95 * thr)
    n_clean = 0
    heavy_unmatched = 0
    for i, p in enumerate(xyz):
        k = tuple(np.round(p, 4))
        if k in clean:
            mass[i] = clean[k]; n_clean += 1
        elif mass[i] >= 100.5 * PARTICLE_MASS:
            heavy_unmatched += 1
    return xyz, mass, {'n': len(mass), 'from_clean': n_clean, 'parsed': len(mass) - n_clean,
                       'unparsed_lines': bad, 'heavy_but_not_in_100P': heavy_unmatched}
