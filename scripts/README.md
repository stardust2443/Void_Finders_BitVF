# scripts/

The pipeline in the order it runs. `voidpipe/` is the shared package every stage imports; all numbers come from
`configs/run_config.json`. Decision and result IDs refer to `docs/decisions.md` and `docs/results.md`.

| Stage | Script | What it does |
|---|---|---|
| **Shared** | `voidpipe/config.py` | geometry, effective volume, binning, mean tracer separation |
| | `voidpipe/cosmology.py` | fiducial cosmology (Aletheia Model 0), halo b_eff, R_min per sample and finder |
| | `voidpipe/halos.py` | robust reader for the Aletheia halo files, exact masses |
| | `voidpipe/lss.py` | EH98 linear P(k), σ(R), Tinker et al. (2010) bias, without external dependencies |
| | `voidpipe/mcmc.py` | data vectors with Hartlap-corrected precision, CBL Vdn model, F calibration, posterior, emcee driver with convergence checks |
| **1. Tracers** | `prepare_clean_halo_catalogs.py`, `convert_halos_to_npy.py` | raw Aletheia files → position catalogues |
| | `setup_aletheia_truth.py` | σ_8 from σ_12, halo masses, Tinker b_eff → `configs/aletheia_derived.json` |
| | `measure_beff_2pcf.py` | b_eff from the halo two-point function |
| | `make_halo_mass_bins.py`, `make_halo_dilutions.py`, `make_halo_shifts.py` | disjoint mass bins, nested random dilutions, periodic box shifts |
| **2. Finders** | `run_bitvf_halos.py`, `run_revolver_halos.py` | BitVF (CosmoBolognaLib) and REVOLVER; VIDE, VERSUS, SIF in their own folders |
| **3. Cleaning** | `clean_voids_halo_revolver.py` | shared cleaning: border cut, rescaling to δ = −0.79, TOUCH (also used by VIDE, VERSUS, SIF) |
| | `clean_voids_halo.py` | the same cleaning for BitVF catalogues |
| **4. VSF** | `bin_cleaned_finders.py` | dn/dlnR and spatial-jackknife covariance, any bin width and number of regions |
| | `jackknife_64_cov_v2.py` | the earlier 64-region products (standard bins) |
| **5. Calibration** | `rmin_scan_all.py` | R_min and F per catalogue by the χ² rule; `--fix-F` for the density test |
| | `joint_jackknife_bias.py` | F(b_eff σ_8) line across samples with a joint jackknife |
| | `heldout_bias_prior.py` | held-out F priors (line from the other samples) for the MCMC run lists |
| | `paired_jackknife_finders.py` | F differences between finders on the same haloes |
| | `density_fixed_calibration.py` | fixed-calibration VSF test vs density (R02) |
| | `check_vdn_monotonic.py`, `scan_vdn_glitches.py` | checks of the CBL Vdn model (R07, R09) |
| **6. Inference** | `run_vsf_inference.py` | one configuration and seed: calibrate, then sample |
| | `run_queue_local.sh`, `submit_vsf_array_packed.sh` | resumable local queue; SLURM array (site-specific header) |
| | `assess_run.py`, `check1_mcmc_summary.py` | convergence across seeds, truth level, pulls; scatter tables |
| | `env_check.py` | checks that the interpreter can run the engine |
| **7. Figures** | `plot_vsf_fits_finders.py`, `plot_F_lines_finders.py`, `plot_contours_finders.py` | full-density comparison (R10–R12) |
| | `plot_contours_density.py`, `plot_metrics_density.py`, `dens_runs.py` | density test (R13, R14) |
| | `plot_F_vs_density_n50.py`, `plot_Fdens_test.py`, `plot_dilution_vsf_pulls.py` | BitVF Nrec 50 and the fixed vs per-density F test (R16, R18) |
