# Analysis decisions

Choices that shape the analysis, with the reason for each. Most were set or agreed with the supervisor; D05, D09
and the BitVF threshold in D20 were my own choices. Superseded
decisions stay listed so that older results can be read in their context. Numbering follows the project log
(D11 concerned internal project organisation and is omitted).

| ID | Decision | Status |
|---|---|---|
| D01 | Fiducial = Aletheia Model 0 | active |
| D02 | F(b_eff σ_8) parameterisation with a joint-jackknife prior | active |
| D03 | Vdn model, TOUCH cleaning at δ = −0.79, EH98 P(k) | active |
| D04 | BitVF Nrec 1, threshold 10⁻² | superseded by D20 |
| D05 | At least 20 voids per bin | active |
| D06 | R_min by a χ² rule, bins convention open | superseded by D12 |
| D07 | Density test by random nested dilution, calibration fixed | active |
| D08 | Library changes go upstream through a personal branch | active |
| D09 | Filter the Vdn glitches | active |
| D10 | VERSUS native-TOUCH first | superseded by D13, D17 |
| D12 | R_min: χ²_red ≈ 1 for every mass selection | active |
| D13 | VERSUS/VIDE on native catalogues | superseded by D17 |
| D14 | Main goal: Ω_m–σ_8 contours for all finders and samples | active |
| D15 | Run every finder native and cleaned | superseded by D17 |
| D16 | About 10 bins per fit; half-width bins | active |
| D17 | The same cleaning for every finder | active |
| D18 | Central test: cosmology vs tracer density | active |
| D19 | Quantify numerical scatter first, then stricter acceptance | active |
| D20 | BitVF baseline Nrec 50, threshold 10⁻³ | active |
| D21 | Nrec 50 only; keep scatter sources separate | active |

---

**D01 · Fiducial cosmology.** Aletheia Model 0: Ω_m = 0.3186, σ_8 ≈ 0.828 (from σ_12 = 0.825 with CAMB), h = 0.67,
n_s = 0.96 (0.97 in the published table is a typo). Read from `voidpipe.cosmology.fiducial()`, never hard-coded.
The Planck 2018 values used in the thesis are kept only to reproduce old numbers (`VOID_FIDUCIAL=planck18`).

**D02 · Effective-bias parameterisation.** F = C_slope · b_eff σ_8 + C_offset (Contarini et al. 2023), with b_eff
from the halo 2PCF. Calibrate each finder on the original samples with a joint jackknife across samples, and use the
full 2 × 2 covariance of (C_slope, C_offset) as a Gaussian prior; the two are strongly anti-correlated.

**D03 · Model and cleaning.** The Vdn model assumes non-overlapping voids, hence TOUCH (largest first) after
rescaling every void to δ_tr = −0.79. Calibration and inference use the same P(k); EH98 is adequate (≤ 0.2σ shape
difference from CAMB). Overlapping catalogues inflate F and fail the fit.

**D04 · BitVF Nrec 1, threshold 10⁻², σ_sm 0, seed 42 — superseded by D20.** The earlier evidence for Nrec 1 came
from unseeded runs (R01).

**D05 · At least 20 voids per bin.** Jackknife errors from bins with 5–10 voids shrink with downward fluctuations
and produce spurious pulls (−5.6σ from one 10-void bin).

**D06 · R_min from a χ² rule per finder — superseded by D12.**

**D07 · Density test design.** Dilute 100P at random, nested, so b_eff stays fixed; calibrate each finder at full
density; test diluted VSFs with the calibration fixed; recalibrate only where the model fails.

**D08 · Upstream changes.** Changes to CosmoBolognaLib go to a personal branch, one commit per change, and are
reviewed and merged by the maintainers; analysis builds are kept separate from development builds.

**D09 · Vdn glitch filter.** Median of three neighbouring bias-grid points in every fitter, a three-point guard in
the likelihood (R07).

**D10 · VERSUS native-TOUCH first — superseded.**

**D12 · R_min: χ²_red ≈ 1, independently for every mass selection and finder.** The δ = −0.79 threshold is
motivated for dark matter, not for biased haloes, so 2 R_floor is only an indicative scale (R02), not the cut.

**D13 · Native catalogues for VERSUS and VIDE — superseded by D17.** Kept as a finding: the Vdn model fits no native
catalogue (R09).

**D14 · Main goal.** Compare Ω_m–σ_8 contours for all finders and mass selections, only for catalogues where the
model fits.

**D15 · Native and cleaned for all finders — superseded by D17.**

**D16 · About 10 bins per fit, never 2–3.** A size function fitted with a handful of points is not meaningful even
when χ²_red is acceptable. Bin width halved (ΔlnR = 0.059) with 125 jackknife regions so the Hartlap factor stays
≥ 0.9; working rule ≥ 6 bins, aiming at ~10.

**D17 · The same cleaning for every finder.** Each finder's centres → rescale to δ = −0.79 by counting haloes →
largest-first TOUCH. Contours compared for every mass selection where the model fits, with R_min from χ²_red ≈ 1 and
a stable F.

**D18 · Central test: cosmology vs tracer density.** At 100 %, per finder: calibrate F and choose the minimum tracer
mass and R_min by fit quality. Fix the calibration and dilute at random, the same levels for all finders; let R_min
grow by the same criterion; compare Ω_m–σ_8 at each density. Success criteria were fixed before any diluted contour
was seen: the lowest density at which the truth stays inside 68 % (95 %); secondary, precision and R_min(n̄). Same bin
edges at every density; error bars from dilution-seed scatter, since nested dilutions are correlated.

**D19 · Numerical scatter, then stricter acceptance.** (1) Re-run each finder on the same parent catalogue changing
only the dilution seed, and propagate the scatter if it is not negligible against σ_post. (2) Then tighten the
acceptance identically for all finders (p ≥ 0.1 or 0.2, ≥ 10 bins) and check whether the truth falls inside 68 % at
full density. A finder that cannot meet the criteria fails.

**D20 · BitVF baseline: Nrec 50, threshold 10⁻³.** The BitVF paper shows that several reconstructions are needed for
convergence, so Nrec = 1 is not a fair baseline. The threshold 10⁻³ is my choice, following the BitVF paper, and
is awaiting the supervisor's confirmation. Kept: σ_sm = 0 (R04), cell size 1 mean separation, a fixed non-zero
seed, one build for all catalogues of an analysis. Every BitVF result at Nrec 1 is provisional until redone.

**D21 · Nrec 50 only; separate scatter sources.** Do not mix error bars from different sources in one plot: at
100 % the scatter is from reconstruction seeds, at lower densities from dilution seeds. Open question it set: is the
rise of F with dilution significant against the dilution-seed scatter? (Yes, R16.)
