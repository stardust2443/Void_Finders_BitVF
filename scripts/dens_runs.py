"""dens_runs.py (2026-11-25): which density-test runs the plot scripts read.
DENS_NREC50=1 swaps BitVF Nrec 1 for BitVF Nrec 50 threshold 1e-3: diluted samples = *_dens_fixF_n50t3 runs, 100 % anchor =
seed 42 with its own calibration (F 1.504, the fixed-F prior of the diluted runs). Other finders unchanged.
SUF is appended to output file names ('' or '_n50')."""
import glob
import os

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
N50 = os.environ.get('DENS_NREC50') == '1'
SUF = '_n50' if N50 else ''
MC = os.path.join(REPO, 'data/mcmc_v2')


def assessments():
    fs = sorted(glob.glob(os.path.join(MC, '*_dens_fixF_assessment.json')))
    if N50:
        fs = [f for f in fs if not os.path.basename(f).startswith('halo_bitvf_')]
        fs += sorted(glob.glob(os.path.join(MC, 'halo_bitvf_*_dens_fixF_n50t3_assessment.json')))
        fs.append(os.path.join(MC, 'halo_bitvf_100P_touch_R18.127_aletheia_gauss_dens_ownF_n50t3_s42_rulefail_assessment.json'))
        assert all(os.path.exists(f) for f in fs)
    return fs


def bitvf_scans():
    """fixed-F R_min scans for BitVF (None = caller's default)."""
    return sorted(glob.glob(os.path.join(REPO, 'data/density_central/scan_fixF_n50t3_*/rmin_scan.json'))) if N50 else None
