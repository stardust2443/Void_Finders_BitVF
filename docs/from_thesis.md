# What changed since the MSc thesis

The thesis repository ([`stardust2443/cosmology_thesis`](https://github.com/stardust2443/cosmology_thesis)) records
the analysis as it stood at submission. Re-examining it after submission changed several inputs, and with them some
of its headline numbers. This page says which thesis results still stand, which have been replaced, and why. It is
here so that nobody has to reconcile the two repositories by themselves.

## Inputs that changed

| | Thesis | Now | Why |
|---|---|---|---|
| Fiducial ("true") cosmology | Planck 2018: Ω_m = 0.315, σ_8 = 0.811 | Aletheia Model 0: Ω_m = 0.3186, σ_8 = 0.828, n_s = 0.96 | Aletheia is not run at Planck 2018; the particle mass in the halo files independently gives Ω_m = 0.3185 (D01) |
| BitVF reproducibility | runs not seeded (library bug) | seed passed to the reconstruction; catalogues regenerated | R01 |
| BitVF settings | 1 reconstruction | 50 reconstructions, threshold 10⁻³ | D20 |
| Bias model | b_void = B_slope · b_eff + B_offset | F = C_slope · b_eff σ_8 + C_offset (Contarini et al. 2023), b_eff from the 2PCF | D02 |
| Binning and covariance | standard bins, 64-region jackknife, bins with ≥ 1–5 voids | half-width bins (≈ 10 per fit), 125 regions, ≥ 20 voids per bin | D05, D16 |
| Scale cut | chosen per sample | one rule for all: χ²_red ≈ 1, p ≥ 0.05, ≥ 6 bins, stable F | D12 |
| Calibration prior | fitted at the true cosmology on the same catalogue | held-out where possible (line from the other samples) | see below |
| Sampler | 32 walkers × 1500 steps | 64 walkers from the prior, run to N/τ ≥ 50, four seeds that must agree | methods §6 |
| Vdn numerical glitches | unknown | filtered in fitters and likelihood | R07 |

## Thesis results, one by one

**"Universality of the linear void barrier slope, B_slope ≈ 0.91 for BitVF and REVOLVER (0.07σ apart)."**
The numbers are superseded: they used the Planck 2018 fiducial, unseeded BitVF catalogues and the old binning,
and B_slope belongs to a different parameterisation. **The qualitative finding holds so far, at one BitVF
reconstruction; it has not been redone at 50.** With the same cleaning, BitVF and REVOLVER give the same
F(b_eff σ_8) line within errors: F = 1.412 ± 0.021 and 1.417 ± 0.023 at the pivot, slopes 1.02 ± 0.05 and
1.10 ± 0.09, REVOLVER from three samples (R11). It is not universal across finders: VERSUS needs a much larger F,
and VIDE 2.0, with the same basins as REVOLVER but different centres, differs by 5σ (R06), which points to the
choice of void centre as what sets the calibration.

**"σ_8 recovered to 1.2 % precision from haloes (0.8208 ± 0.009)."** Withdrawn, for two reasons. The value was
compared with the wrong truth (0.811 instead of 0.828). More importantly, a prior test on the halo samples showed
that freeing the bias parameter leaves Ω_m almost unchanged but widens σ_8 about 18-fold: the VSF *shape* sets Ω_m,
while its *amplitude* is degenerate between σ_8 and the void bias. The 1.2 % came from calibrating the bias at the
true cosmology on the same catalogue, so it measured the calibration, not σ_8. This is why the current analysis
uses held-out calibrations and treats full-density anchors as circular (R11, R12).

**"REVOLVER is incompatible with the Vdn model (χ²/ν 3–8, S-shaped residuals)."** Softened. With the current
binning and rule, cleaned REVOLVER 100P passes and 75P/50P pass marginally (p ≈ 0.07); 30P still fails (R10). BitVF
fits more samples and more comfortably, but "incompatible" was too strong. What does hold: no *native* catalogue,
REVOLVER or otherwise, is described by Vdn without the cleaning (R09).

**"TOUCH (no overlap) is required by Vdn; CENTER (50 % overlap) breaks volume conservation."** Stands, and was
confirmed with the corrected inputs: CENTER pushes Ω_m high along the degeneracy while χ² stays acceptable, which
is why χ² alone cannot catch it.

**Dark-matter subsample results (250 h⁻¹Mpc box).** The thesis normalised the VSF by 250³ while the cleaning keeps
centres in 210³ (a factor 1.687); corrected products exist, but the DM box is not part of this project and its
numbers are not repeated here.

## What this project adds

The thesis compared two finders at full density. This project compares four finders (a fifth is set up) under identical
cleaning and statistics, measures their numerical scatter, and tests how each degrades as tracers are removed,
which is the question that matters for sparse galaxy surveys (R13–R18). So far the answer is not the one expected
for BitVF (README, R16).
