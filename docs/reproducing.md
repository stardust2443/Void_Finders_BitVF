# Reproducing the analysis

## Software

| Component | Version used | Notes |
|---|---|---|
| Python | 3.12 | `pip install -r requirements.txt` |
| CosmoBolognaLib | master (Nov 2026) with Python bindings | Vdn model and BitVF. Set `CBL_HOME` to the build directory; on macOS also `DYLD_LIBRARY_PATH=$CBL_HOME` |
| REVOLVER | [seshnadathur/Revolver](https://github.com/seshnadathur/Revolver) | set `REVOLVER_DIR`; it runs in its own virtual environment |
| VIDE 2.0 | `vide_public` master 705dd38b | own virtual environment, see `vide_pipeline/README.md` |
| VERSUS | `pip install VERSUS` | `versus_pipeline/` |
| SIF | commit 833fd56c, built from source | own process (OpenMP runtime clash with CBL), see `sif_pipeline/README.md` |

All BitVF catalogues of one analysis must come from one build: the Mac and cluster builds differ by a few voids per
sample (D04, D20).

## Data

The Aletheia halo catalogues are not public and are not distributed here. With access, place the raw files as
`AletheiaForArun/z0p00/halos_<sample>_<mass>e10.dat`. Everything the pipeline writes goes under `data/`, which git
ignores. The tests in `tests/test_pipeline_core.py` need no data; the data-dependent checks skip themselves.

## Run order

Commands run from the repository root. `VOID_BINNING=half_jk125` selects the current binning for every script that
loads a data vector.

```bash
# 1. Tracers
python scripts/prepare_clean_halo_catalogs.py            # raw files -> data/halos/z0p00/halos_<S>_xyz.dat
python scripts/convert_halos_to_npy.py                   # .dat -> .npy
python scripts/setup_aletheia_truth.py                   # sigma_8, exact masses, Tinker b_eff -> configs/aletheia_derived.json
python scripts/measure_beff_2pcf.py                      # b_eff from the halo 2PCF -> data/halos/beff_2pcf_*.json
python scripts/make_halo_mass_bins.py                    # disjoint mass bins
python scripts/make_halo_dilutions.py --sample 100P --seed 2026   # nested random dilutions (repeat per seed)

# 2. Void finders (one sample shown)
python scripts/run_bitvf_halos.py --sample 100P --nrec 50 --threshold 1e-3 --seed 42
python scripts/run_revolver_halos.py --sample 100P
bash   vide_pipeline/scripts/run_vide_sample.sh 100P     # inside the VIDE environment
python versus_pipeline/scripts/run_versus_halos.py --sample 100P

# 3. Shared cleaning: border cut, rescaling to delta = -0.79, TOUCH
python scripts/clean_voids_halo.py --sample 100P --criterion touch            # BitVF
python scripts/clean_voids_halo_revolver.py --sample 100P --criterion touch   # REVOLVER
python vide_pipeline/scripts/reader_vide.py 100P && python vide_pipeline/scripts/clean_vide.py --sample 100P
python versus_pipeline/scripts/clean_versus_harmonised.py --sample 100P

# 4. VSF and jackknife covariance (half-width bins, 125 regions)
python scripts/bin_cleaned_finders.py --dlnr-factor 0.5 --n-side 5

# 5. Scale cuts, calibration lines, held-out priors
export VOID_BINNING=half_jk125
python scripts/rmin_scan_all.py --nu-min 5                                    # R_min and F per finder and sample
python scripts/joint_jackknife_bias.py --finder bitvf --rmin-from-scan <scan json>
python scripts/heldout_bias_prior.py <line json> configs/runs_contours_half.txt

# 6. Posteriors (4 seeds per configuration) and assessment
scripts/run_queue_local.sh configs/runs_contours_half.txt 6 4                 # or the SLURM array:
# RUNS=$PWD/configs/runs_contours_half.txt sbatch --array=0-<N-1> scripts/submit_vsf_array_packed.sh
python scripts/assess_run.py data/mcmc_v2/<run_stem>

# 7. Density test: R_min with F fixed at the 100 % value, then posteriors per density
python scripts/rmin_scan_all.py --fix-F <F_100>,<sigma_F> --samples 100P_d900 100P_d750 ...
scripts/run_queue_local.sh configs/runs_density_central_all.txt 6 4
python scripts/plot_contours_density.py
python scripts/plot_F_vs_density_n50.py
FDENS_RMIN=19.2352 python scripts/plot_Fdens_test.py
```

`configs/runs_*.txt` are the run lists behind R12 (`runs_contours_half.txt`), R14 (`runs_density_central_all.txt`)
and R18 (`runs_bitvf_n50t3_Fdens.txt`); each line holds the arguments of one `run_vsf_inference.py` call.

## Determinism checks

- BitVF: two runs with the same seed must give identical voids; only the output row order may differ, so the
  cleaning sorts by position.
- REVOLVER and VERSUS re-runs are bit-identical; VIDE differs by one or two voids.
- MCMC: four seeds per configuration with R̂ < 1.01 and agreeing 68 % bounds; `assess_run.py` flags failures.
