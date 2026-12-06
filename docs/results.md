# Results log

Working results in the order they were obtained. Each entry separates what was **measured** from how it is
**read**, and lists what is **not yet checked**. Truth: Ω_m = 0.3186, σ_8 = 0.8278. "σ_post" is the posterior
standard deviation of the run in question; "truth level" is the 2D credible level at which the truth lies
(0 % = at the peak, 68 % = on the 1σ contour).

Status tags: **current** · **provisional** (BitVF at Nrec = 1, being redone at Nrec = 50, D20) ·
**superseded for BitVF** (the Nrec = 50 result differs; see the entry) · **setup** (tools validated, no science result yet).

| ID | Topic | Status |
|---|---|---|
| R01 | BitVF ignored the seed | current |
| R02 | Discreteness floor of the cleaning | current (BitVF Nrec 1, REVOLVER) |
| R03 | Calibration lines on CBL master, standard bins | superseded by R11 |
| R04 | Divergence smoothing breaks Vdn for haloes | current |
| R05 | BitVF crash on a cell face | current |
| R06 | VIDE 2.0 vs REVOLVER centres | current |
| R07 | Vdn glitches in CBL | current |
| R08 | Disjoint mass bins give the same line | superseded by R11 |
| R09 | R_min scan, standard bins, native and cleaned | current (native result) |
| R10 | R_min scan, half bins | provisional |
| R11 | F lines per finder | provisional |
| R12 | Ω_m–σ_8 at full density, all finders | provisional |
| R13 | Fixed-F R_min vs density | superseded for BitVF (R16) |
| R14 | Contours vs density | superseded for BitVF (R15, R16) |
| R15 | Finder and dilution scatter | provisional for BitVF |
| R16 | BitVF Nrec 50: reconstruction scatter and F vs density | current |
| R17 | SIF/exodus set-up and validation | setup |
| R18 | Fixed vs per-density F: effect on Ω_m, σ_8 | current |

---

### R01 · BitVF box runs ignored the seed
**Measured.** `BitVFbox` stored the user seed but never passed it to the optimal-transport reconstruction, which
then drew a random seed each run. Run-to-run scatter in F was 0.75 σ_JK (8 runs of 100P). The fix was already on
CosmoBolognaLib master; after a clean rebuild four runs are identical with one thread and with all cores.
**Consequence.** All BitVF catalogues made before 14 Nov 2026 were regenerated.

### R02 · The discreteness floor of the cleaning controls the density test
**Measured.** Rescaling by counting tracers has a hard minimum radius R_floor = (3 / 4π·0.21·n̄)^{1/3} ≈ 1.04 MPS;
the predicted minima match the observed ones. With the calibration fixed, the diluted VSF fits at every density
when R_min ≳ 2 R_floor (χ²/ν ≈ 1, free F within 1σ); below that F is high by 0.12–0.25 (4–8σ). Same for BitVF and
REVOLVER, reproduced over four dilution seeds. Rescaling full-density centres with sparse tracers reproduces the
shift for both finders.
**Read.** The limit comes from the cleaning, not from the finder. Usable to about 25 % of 100P with standard bins.
2 R_floor is a diagnostic, not the cut (D12).

### R03 · Calibration lines on CBL master (standard bins) — superseded by R11
BitVF C_slope 1.114 ± 0.066, C_offset 0.443 ± 0.049; REVOLVER 1.274 ± 0.074, 0.288 ± 0.057.

### R04 · Divergence smoothing breaks the Vdn fit for haloes
**Measured.** Smoothing the divergence field by 1 mean separation gives χ²/ν 36–50 for the most massive bin and an
F that drifts with the cut; without smoothing F is stable. **Consequence.** σ_sm = 0 everywhere.

### R05 · BitVF crash on the 50P sample
**Measured.** One tracer lay 10⁻¹⁴ above a grid-cell face; the cell index and the face position, computed in two
different ways, disagreed, and the strict test found no exit face. **Fix.** Accept only correctly oriented faces
within a 10⁻⁹ tolerance (`find_crossing_face`), with a Boost regression test; catalogues are otherwise identical.

### R06 · VIDE 2.0: the REVOLVER basins with different centres
**Measured.** 12,310 vs 12,349 voids on 100P, radii within 1 %, but centres 0.5 R_eff apart (VIDE uses the
volume-weighted barycentre). Paired jackknife at R_min = 20: F(VIDE) − F(REVOLVER) = −0.042 ± 0.008;
F(REVOLVER) − F(BitVF) = +0.007 ± 0.007.
**Read.** With the same cleaning, the choice of centre alone moves F by 5σ.

### R07 · CosmoBolognaLib's Vdn returns wrong values at isolated points
**Measured.** At isolated values of the bias parameter the model is off by −23 % to +45 % (typically 1–2 %), in
both scalar and vector calls. A scan of 77,490 grid values found 14, all single points, and their positions change
with the set of radii in the call.
**Read.** A numerical artefact in the library, not physics. **Handled** by a median filter in the fitters and a
three-point guard in the likelihood (methods §5). To be reported upstream.

### R08 · Disjoint mass bins give the same line (earlier code) — superseded by R11

### R09 · R_min scan on standard bins, native and cleaned catalogues
**Measured.** Under the χ² rule the Vdn model describes cleaned catalogues (BitVF broadly, REVOLVER at 100P) but
none of the native ones (raw basins, no rescaling, no overlap removal), except VERSUS 50P with a large F. Native
watershed VSFs rise to R ≈ 24 h⁻¹Mpc with F pinned at the grid edge; native BitVF basins are too small and too many.
The model rises monotonically with F in every bin up to F ≈ 3.4, so F values up to ~2 are well defined.
**Read.** The Vdn model needs the cleaning; native catalogues are kept as a finding, not used for cosmology (D17).

### R10 · R_min scan on half-width bins — provisional
Rule: smallest R_min with ≥ 6 bins, p ≥ 0.05 and stable F; same cleaning for every finder.

| finder | sample | R_min | bins | F | χ²/ν | p |
|---|---|---|---|---|---|---|
| BitVF | 100P | 17.1 | 10 | 1.493 ± 0.006 | 6.1/9 | 0.73 |
| BitVF | 75P | 18.1 | 8 | 1.462 ± 0.006 | 4.4/7 | 0.73 |
| BitVF | 50P | 15.2 | 11 | 1.398 ± 0.004 | 12.0/10 | 0.29 |
| BitVF | 30P | 16.1 | 9 | 1.361 ± 0.005 | 14.1/8 | 0.08 |
| REVOLVER | 100P | 20.4 | 7 | 1.507 ± 0.008 | 5.3/6 | 0.50 |
| REVOLVER | 75P | 18.1 | 8 | 1.463 ± 0.006 | 13.2/7 | 0.07 |
| REVOLVER | 50P | 18.1 | 7 | 1.413 ± 0.006 | 11.7/6 | 0.07 |
| VERSUS | 100P | 24.4 | 6 | 1.727 ± 0.013 | 9.1/5 | 0.11 |
| VERSUS | 75P | 24.4 | 6 | 1.656 ± 0.011 | 7.9/5 | 0.16 |
| VIDE 2.0 | 100P | 19.2 | 8 | 1.447 ± 0.006 | 8.6/7 | 0.29 |
| VIDE 2.0 | 75P / 50P / 30P | 19.2 / 17.1 / 16.1 | 8 | 1.430 / 1.374 / 1.337 | p 0.59 / 0.70 / 0.34 | |

Also passing: BitVF mass bins B100_200, B200_500, B500_inf. Failing (no cut with ≥ 6 bins and p ≥ 0.05):
BitVF B30_50, B50_75, B75_100; REVOLVER 30P; VERSUS 50P, 30P. Several passes are marginal (p 0.07–0.08).

### R11 · F(b_eff σ_8) lines per finder — provisional
| finder | samples | C_slope | C_offset | corr | F at x₀ = 0.87 |
|---|---|---|---|---|---|
| BitVF cumulative | 100P 75P 50P 30P | 1.016 ± 0.054 | 0.528 ± 0.040 | −0.90 | 1.412 ± 0.021 |
| BitVF mass bins | B100_200 B200_500 B500_inf | 1.012 ± 0.056 | 0.603 ± 0.046 | −0.90 | 1.483 ± 0.021 |
| REVOLVER cumulative | 100P 75P 50P | 1.102 ± 0.090 | 0.458 ± 0.077 | −0.96 | 1.417 ± 0.023 |
| VERSUS cumulative | 100P 75P | 1.86 ± 0.27 | −0.04 ± 0.23 | −0.99 | 1.577 ± 0.037 |

**Read.** With the same cleaning BitVF and REVOLVER give the same line within errors; VERSUS centres need a much
larger F. The BitVF mass-bin line is offset by ≈ +0.07 from the cumulative one (not yet understood). Held-out
predictions: REVOLVER within 0.4σ for every sample, BitVF bins within 0.3σ, but BitVF cumulative 75P/50P/30P miss
by +2.1/−2.9/+2.8σ, because on half bins the F values scatter about the line by more than their jackknife errors.

### R12 · Ω_m–σ_8 at full density, all finders — provisional
13 runs, all converged. The truth is inside the 95 % region in every run and inside the 68 % region in 8 of 13.

| run (F prior) | Ω_m | σ_8 | truth level | χ²/ν (p) |
|---|---|---|---|---|
| BitVF 100P (held-out) | 0.320 ± 0.027 | 0.827 ± 0.010 | 0.5 % | 6.1/8 (0.64) |
| BitVF 50P (held-out) | 0.288 ± 0.023 | 0.814 ± 0.007 | 89 % | 5.9/8 (0.66) |
| BitVF 30P (held-out) | 0.337 ± 0.028 | 0.849 ± 0.009 | 91 % | 13.8/7 (0.06) |
| REVOLVER 100P (held-out) | 0.337 ± 0.049 | 0.838 ± 0.021 | 7 % | 5.3/5 (0.39) |
| REVOLVER 50P (held-out) | 0.400 ± 0.046 | 0.852 ± 0.017 | 88 % | 8.2/5 (0.14) |
| VERSUS 100P (calibrated, circular) | 0.44 ± 0.08 | 0.89 ± 0.04 | 80 % | 6.5/4 (0.17) |
| VIDE 2.0 100P (calibrated, circular) | 0.258 ± 0.037 | 0.810 ± 0.014 | 76 % | 5.9/6 (0.43) |

**Read.** At 100P BitVF, REVOLVER and VIDE agree; VERSUS is pushed along the degeneracy to high Ω_m–σ_8. The
BitVF 50P/30P offsets follow the held-out F misses of R11: the prior, not the fit, drives them.

### R13 · Fixed-F R_min vs tracer density — provisional
**Measured.** With F fixed at its 100 % value, the lowest R_min that passes rises as haloes are removed, and below
≈ 50 % no cut passes for any finder: the largest cut that still leaves 6 bins with 20 voids each (R ≈ 22–23 h⁻¹Mpc
in a 1 h⁻¹Gpc box) falls below 2 R_floor between 50 % and 25 %. Logistic fits to pass/fail over seeds and densities
put the 50 % failure point at n̄ ≈ 1.64 × 10⁻³ (VERSUS, 80 % of 100P), 1.00 × 10⁻³ (BitVF, 49 %),
0.96 × 10⁻³ (REVOLVER, 47 %) and 0.75 × 10⁻³ h³Mpc⁻³ (VIDE 2.0, 36 %). The logistic form and the "survival"
definition were chosen after the scan had been seen. **At Nrec 50 the BitVF failure point moves up to ≈ 70 %
[67, 75] (R16).**
**Read.** A finder-independent geometric limit from the shared cleaning sets most of the range; the finders differ
in how close to it they survive. Relaxing to ≥ 4 bins adds only isolated passes.

### R14 · Contours vs density — provisional
**Measured** (44 passing configurations, 4 seeds × 64 walkers each, all converged).
- BitVF: tight and unbiased from 100 % to 60 % (σ_Ωm ≈ 0.02–0.03, best-combination pull ≤ 1.4). At 55 % and 47 %,
  and for some dilution seeds at 50–75 %, posteriors widen about 3× and move to Ω_m ≈ 0.38–0.43.
- REVOLVER: passes from 100 % to 42 %, but the Ω_m medians sit low (0.21–0.30) at every density.
- VERSUS: only 75–100 % pass; broad (σ_Ωm ≈ 0.075) and high (Ω_m ≈ 0.41–0.44).
- VIDE 2.0: passes down to 18 %, but with Ω_m 0.16–0.30 and the truth at the 87–100 % level at most densities
  ≤ 75 %: it passes the VSF scan but is biased in the contours.
- Precision of the best-constrained combination σ_8 Ω_m^α: VIDE 1.0–1.4 %, REVOLVER 1.2–1.7 %, BitVF 2.3–3.8 %,
  VERSUS ≈ 5 %. The watershed posteriors are thin ellipses along the degeneracy; BitVF's are nearly round, with the
  tightest marginal errors on Ω_m and σ_8 separately.
**Read.** Passing a fit is not accuracy. On one dilution realisation per density BitVF looked closest to the
truth, but this did not survive more seeds: with ten dilution seeds the truth is inside BitVF's 68 % region in
9/10, 5/10 and 2/10 runs at 90, 75 and 50 % (R15), and at Nrec 50 the fixed-F fit itself fails earlier (R16).

### R15 · Numerical and dilution scatter — provisional for BitVF
**Measured.** Same 100P haloes, finder re-runs (BitVF seeds, periodic shifts for the others): Ω_m scatter
0.29 σ_post (REVOLVER), 0.44 (VERSUS), 0.61 (VIDE 2.0), 0.72 (BitVF at Nrec 1). Ten dilution seeds at
90/75/50 %: the scatter is 0.2–0.4 σ_post for VERSUS and 0.7–1.0 σ_post for REVOLVER and VIDE already at 90 %.
REVOLVER's mean Ω_m drifts down with density (0.326 → 0.268 → 0.235, 6–11 standard errors from its 100 % value);
VERSUS sits +1.2 to +1.4 σ_post high and VIDE −1.2 to −2.4 σ_post low at every density. BitVF (Nrec 1): mean Ω_m
−0.5, −1.3 and +0.1 σ_post from the truth at 90, 75 and 50 %, with the truth inside the 68 % region in 9, 5 and 2
of 10 runs; its seed scatter includes the Nrec 1 finder noise, so it is not a pure dilution scatter.
**Read.** Dilution scatter is not negligible and has to be propagated. One parent catalogue means these numbers
test stability and density dependence, not unbiasedness over realisations of the Universe.

### R16 · BitVF at Nrec 50: reconstruction scatter and F vs density — current
**Measured** (100P, reconstruction seeds 42–51 plus three box shifts; F calibrated per run).
- Cleaned voids: 10,640 ± 56 per seed. All 13 MCMCs converged.
- Ω_m scatter over the 10 seeds: 0.57 σ_post (0.72 at Nrec 1); 0.27 σ_post over the 6 seeds that pass the
  R_min rule, similar to the box-shift scatter of REVOLVER (0.29, four shifts; a different test). Mean Ω_m − truth: −0.20 σ_post over all seeds.
- 4 of 10 seeds fail the R_min rule at 100 %. All seeds share one residual pattern against Vdn, largest at
  R ≈ 21.7 h⁻¹Mpc (mean pull +2.2σ), with a deficit in the largest bin. The excess survives shifting the bin grid
  by ¼–¾ of a bin, is absent from REVOLVER and VIDE on the same haloes, and is absent at Nrec 1. The bin-to-bin
  scatter between seeds (0.6–1.1 σ_JK) is not in the jackknife covariance.
- The R ≈ 22 excess is +3.3σ against Vdn (global p = 0.0075) and remains with threshold 10⁻².
- Stricter acceptance (D19) at 100 %: with p ≥ 0.1 or 0.2 the truth stays inside 68 % for every passing seed (8/8,
  6/6); with ≥ 10 bins no seed passes.
- **F vs density** (Nrec 50, 10 dilution seeds per density, reconstruction seed fixed): F rises by
  0.0093 ± 0.0003 per 10 % of haloes removed at R_min = 18.1 (0.0080 ± 0.0003 at 21.7), and it rises in all 10
  dilution seeds. The quoted error treats densities as independent; nested dilutions are correlated, so it is
  optimistic. At Nrec 1, F stays flat down to ≈ 65 %; the drift comes from Nrec, not from the convergence
  threshold.
- **Density test at Nrec 50** (fixed F, 10 dilution seeds): the fit passes for 10, 7 and 0 of 10 seeds at 90, 75
  and 50 %; failure point ≈ 70 % [67, 75], against ≈ 49 % at Nrec 1 (R13). Ω_m scatter over dilution seeds:
  0.88 σ_post at 90 %, 1.79 at 75 %.
**Not checked.** Whether the R ≈ 22 feature is set by the cleaning acting on Nrec 50 voids; adding the finder
noise to the likelihood.

### R17 · SIF/exodus: set-up and validation — setup
**Measured.** Built at commit 833fd56c (C tests 25/25, Python tests 404 passed). Planted empty spheres in a Poisson
box (n̄ ≈ that of 100P): all 40 found, and δ(<R) recounted about SIF's own centres is −0.790 ± 0.008. On a sparse
mock the shared cleaning dropped two thirds of SIF's voids: the rescaling samples δ only at mid-points between
tracer distances, while the minimum of the counted contrast sits just inside a tracer.
**Read.** At δ = −0.79 exodus already uses our radius definition and a TOUCH-like rule, so native and cleaned SIF
should differ only through this mid-point sampling, which acts on every finder alike. Nothing run on Aletheia yet.

### R18 · Fixed vs per-density F: effect on Ω_m and σ_8 — current
**Set-up.** BitVF Nrec 50, threshold 10⁻³; densities 90–50 % with 10 dilution seeds each, plus the 100 % anchor;
R_min = 19.2 h⁻¹Mpc everywhere (the anchor, reconstruction seed 42, fails p ≥ 0.05 at every cut). Case 1: F fixed at the 100 % value (1.508). Case 2: F at the mean calibrated value
of that density (1.513 at 90 % → 1.557 at 50 %). Same prior width in both cases, so only the centre moves.
161 runs, all converged.
**Measured** (mean pull over seeds, case 1 / case 2).
- σ_8: +0.8 / +0.5 at 90 %, rising to +4.4 / +1.6 at 50 %. Truth inside the 95 % region at 50 %: 0/10 vs 7/10.
- Ω_m: identical in both cases within 0.005; +0.6 at 90 % and +1.7 to +2.8σ below 90 %.
- VSF pulls at the truth (case 2): at ≤ 80 % the data lie above Vdn at R ≈ 20–23 h⁻¹Mpc and 1.9–2.6σ below it in
  the largest bin (R ≈ 29). The high-Ω_m, high-σ_8 solution steepens the model and halves χ².
**Read (interpretation, not yet tested).** The drift of F with density mostly biases σ_8, the amplitude. The
remaining Ω_m bias looks like the cosmology absorbing a change in VSF shape, a deficit of the largest voids relative
to Vdn, which no single F can fix.
**Running / planned.** The same test at R_min = 21.7, which drops the two smallest bins (running), and at Nrec 1
(planned), to see what drives the Ω_m bias.

![F fixed vs per density](../figures/fig_F_fixed_vs_per_density.png)
![VSF pulls vs density](../figures/fig_dilution_vsf_pulls.png)
