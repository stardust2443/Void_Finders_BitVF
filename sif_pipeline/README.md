# sif_pipeline — SIF / exodus as a fifth void finder

SIF (Luca Palmieri, <https://github.com/lucapalmi/sif>, GPL-3.0, docs <https://lucapalmi.github.io/sif>) is a C99
library with Python bindings (`pysif`) holding the **exodus** void finder, VSF/profile measurements and VSF models
(SvdW, Vdn, excursion-peak, EVM). Pinned commit: **`833fd56c2077633c05c962a44db266d32e3fbfd9`** (master,
2026-11-23). pip reports it as pysif 0.5.0, but master differs from the PyPI 0.5.0 wheel in
breaking ways (excursion-peak centres, independent exodus settings, `delta_nl` argument of the size functions), so
**build from the commit, do not `pip install pysif`.**

Set up and tested 2026-12-06 on Linux x86_64 (gcc 13, FFTW 3.3.10, HDF5 1.10):
C tests 25/25, Python tests 404 passed / 10 skipped. Not yet built on the Mac.

## What exodus is, in our notation
A void is a sphere of centre q and radius R such that (1) q is not inside a larger void (overlap fraction 0 for
excursion-set: spheres may not overlap at all), (2) q is a minimum / below-threshold cell of the density field
top-hat smoothed at the current rung, and (3) **R is the largest radius at which the enclosed tracer contrast
crosses the threshold**, measured by counting tracers (not on the grid). exodus walks a ladder of radii from the
largest down; the top rung must come out empty.

At threshold −0.79 point (3) is the radius definition of our cleaning (`rescale_single_void`), and excursion-set's
no-overlap rule is TOUCH. So SIF native ≈ "already cleaned"; `clean_sif.py` measures how close.

Variants (`--variant`): `excursion-set` (default: every below-threshold cell is a candidate, no overlap — the voids
of the Vdn/SvdW excursion-set picture), `excursion-peak` (local minima only, overlap up to the centre — the finder
meant for SIF's excursion-peak model), `lagrangian-overlap` (no overlap on R_L = R(1+δ)^{1/3}), `peak-gaussian`
(excursion-peak with centres refined between nodes; grid-stable from R ≈ 6 Δx instead of 10 Δx).

## Install (Mac, once)
```bash
brew install cmake fftw libomp hdf5
cd ~/projects && git clone https://github.com/lucapalmi/sif.git && cd sif
git checkout 833fd56c2077633c05c962a44db266d32e3fbfd9
python -m pip install --user --break-system-packages . \
    -C cmake.define.OpenMP_ROOT=$(brew --prefix libomp)
# if FFTW's OpenMP backend misbehaves (crash / wrong numbers), rebuild with: -C cmake.define.SIF_FFTW_THREADING=threads
python -m pip install --user --break-system-packages pytest
cd /tmp && python -m pytest -q ~/projects/sif/tests/python   # expect no failures (Linux build: 404 passed, 10 skipped)
```
Keep SIF in its own process: never `import cbl` and `import pysif` in one interpreter (pysif links LLVM libomp,
CBL links GCC libgomp; two OpenMP runtimes in one process can deadlock). The scripts here never import CBL.

## Run (from the repository root)
```bash
PY=python3
HALO_SUBDIR=z0p00 $PY sif_pipeline/scripts/run_sif_halos.py --sample 100P          # raw catalogue + checks
HALO_SUBDIR=z0p00 $PY sif_pipeline/scripts/clean_sif.py --sample 100P               # harmonised (D17) -> 'sif'
HALO_SUBDIR=z0p00 $PY sif_pipeline/scripts/clean_sif.py --sample 100P --native      # SIF's own radii -> 'sif_native'
$PY scripts/bin_cleaned_finders.py --dlnr-factor 0.5 --n-side 5 --finders sif sif_native --samples 100P
VOID_BINNING=half_jk125 $PY scripts/run_vsf_inference.py --tracer halo --sample 100P --finder sif \
    --rmin <from the R_min scan> --bgrid 0.80 2.40 --calibrate-only --out-dir data/sif_test
```
Dilutions: `HALO_SUBDIR=z0p00_dil ... --sample 100P_d500`, `HALO_SUBDIR=z0p00_dil_s2027 ... --sample 100P_s2027_d125`.

Defaults and why: threshold −0.79 (our cleaning); grid 768³ (Δx = 1.30 h⁻¹Mpc, excursion-set grid-stable above
R ≈ 13, below the R_min ≈ 18–24 of the current fits); ladder 8 → 70 h⁻¹Mpc in 3 % steps (bottom ≈ R_min / 1.5 or
lower, top above the largest void; the script fails loudly if the top rung is not empty); `ordering='fast'`
(deterministic tie-break by position). Untested on Aletheia: wall time and memory (expect ~6 GB at 768³; a 1000-box
Poisson mock with 0.5 M tracers at 512³ took 50 s on 2 cores; `--save-memory` halves the FFT memory).

## Checks built into the scripts
- `run_sif_halos.py`: top rung empty; δ(<R) recounted with a periodic KD-tree about SIF's own centres for up to 500
  voids holding ≥ 100 expected haloes (must give −0.79); number of overlapping pairs (0 for excursion-set);
  input sha256, settings, SIF commit and timings in `sif_summary_<sample>.json`. A killed run resumes from
  `sif_pipeline/data/checkpoints/`.
- `clean_sif.py`: counts at each cleaning stage, R_resc / R_native − 1 distribution, voids removed by TOUCH.

## Known difference from our cleaning (found 2026-12-06 on a mock; see R17)
`rescale_single_void` evaluates δ(<r) only at **mid-points between successive tracer distances**. The counted
contrast falls continuously between tracers and jumps up at each one, so its minimum sits just inside a tracer,
which mid-points never sample. SIF evaluates the step profile itself, so its R is a tracer distance. On a sparse
mock (n̄ = 5e-4, 25 % of 100P) the cleaning dropped two thirds of SIF's voids above the border cut and shrank
surviving radii by a median 1–2.5 % at R < 26 h⁻¹Mpc; above 26 the median difference is 2e-4. This applies to every finder
through the shared cleaning; its size at 100P and along the dilution series is to be measured on Aletheia.

## Files
- `scripts/run_sif_halos.py` — exodus on one halo sample → `data/raw/voids_raw_sif_<sample>.csv|.h5`, summary json
- `scripts/clean_sif.py` — harmonised cleaning (imports `vide_pipeline/scripts/clean_vide.py`) or `--native`
- Not yet wired in: `sif` and `sif_native` still have to be added as finders in `bin_cleaned_finders.py`,
  `voidpipe/mcmc.py` and `run_vsf_inference.py` before the last two commands above run.
