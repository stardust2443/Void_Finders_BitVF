# Methods

Every number used by the code (box geometry, effective volume, bins, fiducial cosmology, scale cuts) lives in
`configs/run_config.json` and is read through `scripts/voidpipe/`. Decision IDs (Dxx) refer to
[decisions.md](decisions.md), result IDs (Rxx) to [results.md](results.md).

## 1. Simulation and tracers

- **Aletheia Model 0** (Esposito et al. 2024, arXiv:2406.08539): ω_b = 0.02244, ω_c = 0.1206, h = 0.67,
  n_s = 0.96 (D01), σ_12 = 0.825 → Ω_m = 0.3186, σ_8 = 0.8278 (from σ_12 with CAMB through CBL; the EH98
  estimate agrees to 10⁻⁴). The particle mass in the halo files (2.619 × 10¹⁰ h⁻¹M_⊙ for 1500³ particles in
  1 h⁻¹Gpc) independently implies Ω_m = 0.3185, which `tests/test_cosmology_and_halos.py` checks.
- **Haloes at z = 0**, periodic box L = 1000 h⁻¹Mpc. Cumulative samples 100P/75P/50P/30P (at least 100/75/50/30
  particles; 2.06 M to 6.06 M haloes, mean separation 7.9 to 5.5 h⁻¹Mpc) and six disjoint mass bins
  (`make_halo_mass_bins.py`).
- **Effective bias** b_eff from the halo two-point function on large scales, b_eff = √(ξ_hh/ξ_lin)
  (`measure_beff_2pcf.py`), used as the x-axis of the F lines. Tinker et al. (2010) values from the halo masses
  are kept as a cross-check (`setup_aletheia_truth.py`). In the MCMC the threshold is parameterised directly by
  F (δ_v,DM = δ_v,tr / F), so the b_eff value passed to CBL cancels.
- **Dilutions** (`make_halo_dilutions.py`): nested random subsamples of 100P (b_eff unchanged), with several
  dilution seeds per density. **Shifts** (`make_halo_shifts.py`): random periodic translations of the box, used to
  measure the numerical scatter of finders that have no internal seed.

## 2. Void finders

| Finder | Runner | Settings |
|---|---|---|
| BitVF | `scripts/run_bitvf_halos.py` (CosmoBolognaLib `BitVFbox`) | Nrec = 50 reconstructions, convergence threshold 10⁻³, no divergence smoothing, cell = 1 mean separation, fixed seed 42 (D20). Nrec = 1, threshold 10⁻² was the earlier baseline (D04). |
| REVOLVER | `scripts/run_revolver_halos.py` | ZOBOV watershed on the periodic box |
| VIDE 2.0 | `vide_pipeline/` | `vide_public` master 705dd38b, real space, periodic |
| VERSUS | `versus_pipeline/` | box mode, no randoms |
| SIF/exodus | `sif_pipeline/` | commit 833fd56c, excursion-set variant at δ = −0.79 (not yet run on Aletheia) |

## 3. Shared cleaning (D03, D17)

The same three steps for every finder, so that finders differ only through their void centres:

1. **Border cut:** keep centres at least 20 h⁻¹Mpc from every face, giving V_eff = 960³ (h⁻¹Mpc)³.
2. **Rescaling:** count haloes outward from the centre (periodic KD-tree) and take the largest radius at which the
   enclosed contrast is still ≤ −0.79, interpolated between mid-points of successive tracer distances
   (`rescale_single_void` in `scripts/clean_voids_halo_revolver.py`). Centres with no such radius are dropped.
3. **TOUCH overlap removal:** largest void first; a smaller void is removed if its sphere intersects a kept one
   (periodic minimum image).

VIDE, VERSUS and SIF import these functions from the REVOLVER module, so they cannot drift apart. BitVF uses
`scripts/clean_voids_halo.py`, an earlier implementation of the same algorithm with a 45 instead of a 50 h⁻¹Mpc
search radius (`--rmax-probe` changes it).

**Discreteness floor.** With one tracer inside, δ = 1/(n̄ V) − 1 ≤ −0.79 requires V ≥ 1/(0.21 n̄), so no void can
be smaller than R_floor = (3 / 4π·0.21·n̄)^{1/3} ≈ 1.04 × the mean tracer separation (R02;
`tests/test_pipeline_core.py` checks it on a Poisson field). Because the rescaling samples δ only at mid-points
between tracers, it also misses some crossings just inside a tracer; this affects every finder equally (R17).

## 4. Data vector and covariance (D05, D16)

- dn/dlnR in log-spaced bins of width ΔlnR = 0.0593 (half the thesis width), 8 ≤ R ≤ 60 h⁻¹Mpc
  (`scripts/bin_cleaned_finders.py`).
- Covariance from a spatial jackknife over 5³ = 125 cubic regions of 200 h⁻¹Mpc; the Hartlap factor
  (N_jk − p − 2)/(N_jk − 1) multiplies the inverse covariance and stays ≥ 0.9 for about 10 bins.
- Only bins with at least 20 voids enter a fit (jackknife errors from 5–10 voids shrink with downward fluctuations
  and produce spurious pulls).

## 5. Model and calibration (D02, D06, D12)

- **Vdn** size function (Jennings et al. 2013) from CosmoBolognaLib, linear P(k) from Eisenstein & Hu (1998)
  (shape differences from CAMB ≤ 0.2σ on the VSF), linear collapse threshold δ_c ≈ 1.676 at z = 0 for this cosmology, non-linear void threshold
  δ_v,tr = −0.79 in the tracer field.
- **Effective bias.** The threshold in the matter field is δ_v,DM = δ_v,tr / F with
  F = C_slope · b_eff σ_8 + C_offset (Contarini et al. 2023). F is fitted per sample at the fiducial cosmology
  (`run_vsf_inference.py --calibrate-only`); the line is fitted across samples with a joint jackknife that keeps
  the correlations between nested samples (`joint_jackknife_bias.py`), and its 2 × 2 covariance becomes a Gaussian
  prior in the MCMC. **Held-out** priors predict F for one sample from the line fitted on the others
  (`heldout_bias_prior.py`), which removes the circularity of calibrating and testing on the same catalogue.
- **Scale cut R_min** (`rmin_scan_all.py`): the smallest cut with at least 6 bins, χ² p-value ≥ 0.05 and F at the
  next cut within 1σ. In the density test F is held fixed and R_min is allowed to grow; where R_min goes is itself
  a result (D18).
- **Numerical guard.** CBL's Vdn returns wrong values at isolated points of the bias grid (R07). Fitters take the
  median of three neighbouring grid points (`voidpipe.mcmc.model_grid`); the likelihood takes the per-bin median of
  the model at F and F ± 2 × 10⁻⁴ (`VOID_GLITCH_GUARD`).

## 6. Inference

- Parameters (Ω_m, σ_8, F) with flat priors Ω_m ∈ [0.10, 0.60], σ_8 ∈ [0.50, 1.20] and the F prior from §5;
  Ω_b, h, n_s fixed at the truth. The VSF shape constrains Ω_m h, so freeing h would weaken Ω_m.
- `emcee`, 64 walkers **drawn from the prior** (not started at the truth), HDF5 checkpoints, stop when
  N/τ_max ≥ 50 and τ changes by less than 1 %. Each configuration runs with four independent seeds, which must
  agree (R̂ < 1.01 and matching 68 % bounds) (`scripts/voidpipe/mcmc.py`, `scripts/assess_run.py`).
- Reported per run: medians and 68 % intervals, the 2D credible level at which the truth lies, the pull of the
  best-constrained combination σ_8 Ω_m^α, χ²_min/ν with its p-value, and the fraction of samples near prior edges.
- Runs are listed in plain-text run lists (`configs/runs_*.txt`) and executed by a resumable local queue
  (`run_queue_local.sh`) or a SLURM array that packs the four seeds of one configuration into one job
  (`submit_vsf_array_packed.sh`; partitions and modules there are site-specific).

## 7. The density test (D07, D18, D19, D21)

1. At 100 % density, per finder: choose R_min by fit quality and calibrate F.
2. Dilute 100P at random to the same fractions for all finders, keep F and b_eff fixed, rescan R_min.
3. At each density compare the Ω_m–σ_8 posteriors. Primary metric: the lowest density at which the truth stays
   inside the 68 % (and 95 %) region; secondary: precision of the best-constrained combination and R_min(n̄).
   These were fixed before any diluted contour was looked at.
4. Scatter is measured separately for its two sources: **dilution seeds** at each density, and **reconstruction
   seeds** (BitVF) or box shifts (other finders) at 100 %. Nested dilutions make neighbouring densities correlated,
   so error bars come from the seed scatter and densities are not treated as independent.

## 8. Figure conventions

Measured points with error bars and no connecting lines; models as continuous curves on a dense grid; residual
panels show (d − m)/σ_JK with ±1σ and ±2σ bands; log-axis error bars are clipped above zero.
