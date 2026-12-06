# Void-finder robustness to tracer density in void size function cosmology

**Does a dynamical void finder give more robust cosmology from the void size function (VSF) as the tracer
density drops than geometric finders do?** This repository holds the analysis pipeline, the design decisions
and the working results of the post-thesis project that answers this question on the Aletheia N-body haloes.

[![tests](https://github.com/stardust2443/Void_Finders_BitVF/actions/workflows/tests.yml/badge.svg)](https://github.com/stardust2443/Void_Finders_BitVF/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/Python-3.12-blue.svg)](requirements.txt)
[![CosmoBolognaLib](https://img.shields.io/badge/CosmoBolognaLib-master-orange.svg)](https://github.com/federicomarulli/CosmoBolognaLib)
[![License: MIT](https://img.shields.io/badge/License-MIT-lightgrey.svg)](LICENSE)

**Author:** Arun Mitra Kommireddy (MSc Physics, BITS Pilani)  
**Supervisor:** Prof. Federico Marulli (University of Bologna / INAF)  
**Follows:** MSc thesis, [`stardust2443/cosmology_thesis`](https://github.com/stardust2443/cosmology_thesis)
(what changed since then: [docs/from_thesis.md](docs/from_thesis.md))  
**Status:** in progress. Nothing here is published or peer reviewed; every number below is a working result
and may change. Results that rest on settings since replaced are marked as such.

---

## The question

Void counts constrain Ω_m and σ_8 through the VSF, but which voids you count depends on the finder, and survey
tracers are sparse. We take one set of haloes, identify voids with four finders (a fifth is set up), and pass
every catalogue through **the same cleaning and the same likelihood**:

| Finder | Type | Reference |
|---|---|---|
| **BitVF** (Back-in-time Void Finder) | dynamical: optimal-transport reconstruction of the Lagrangian displacement field | Sartori et al. 2026, arXiv:2601.15378 (in CosmoBolognaLib) |
| REVOLVER (ZOBOV) | Voronoi watershed | Nadathur et al. 2019 |
| VIDE 2.0 | Voronoi watershed | Sutter & Wandelt 2026, arXiv:2611.14742 |
| VERSUS | spherical, excursion-set inspired | Findlay & Nadathur 2026, arXiv:2605.03779 |
| SIF / exodus | spherical excursion set | Palmieri, [lucapalmi/sif](https://github.com/lucapalmi/sif) (set up, not yet run on Aletheia) |

None of these finders is my work. BitVF was developed by Sartori et al. and is distributed in CosmoBolognaLib;
the other finders come from their own authors. This project uses them as published, runs them on the same
haloes, and tests them against each other.

Then we **dilute the haloes at random** (90 % … 6 % of the parent sample, several dilution seeds), keep each
finder's calibration fixed at full density, and ask how the Ω_m–σ_8 posterior degrades.
The expectation to test is that BitVF, which reconstructs the dynamics instead of reading the
density field, stays accurate to lower densities.

## Set-up in one paragraph

Aletheia Model 0 (Esposito et al. 2024; Ω_m = 0.3186, σ_8 = 0.828, n_s = 0.96), z = 0 haloes in a periodic
1 h⁻¹Gpc box, cumulative mass cuts 100P/75P/50P/30P (≥ 100, 75, 50, 30 particles) plus disjoint mass bins.
Voids from every finder are **cleaned identically**: each centre is rescaled by counting haloes to the radius
where the enclosed contrast is δ = −0.79, then overlaps are removed largest-first (TOUCH), as the volume-conserving
Vdn model (Jennings et al. 2013) assumes. Haloes are biased tracers, so the Vdn threshold is rescaled by an
effective bias F = C_slope · b_eff σ_8 + C_offset (Contarini et al. 2023), calibrated per finder with a joint
spatial jackknife. VSF in half-width log bins, 125-region jackknife covariance with the Hartlap factor, scale cut
R_min chosen per catalogue by fit quality (χ²_red ≈ 1, p ≥ 0.05, ≥ 6 bins, stable F). Posteriors on
(Ω_m, σ_8, F) with emcee: 64 walkers drawn from the prior, run until N/τ ≥ 50, four independent seeds required
to agree (R̂ < 1.01). Details: [docs/methods.md](docs/methods.md).

## Results so far

Full tables, with what was measured and what is interpretation, are in [docs/results.md](docs/results.md)
(IDs R01–R18). **In short: the expected advantage of BitVF has not shown up so far.** At its current settings
(50 reconstructions) BitVF's calibration drifts with tracer density and its fits fail at higher density than those
of the watershed finders. Most of the usable density range is set by the shared cleaning, not by the finder.

1. **The shared cleaning has a discreteness floor.** Counting tracers to δ = −0.79 cannot return a radius below
   R_floor = (3 / 4π·0.21·n̄)^{1/3} ≈ 1.04 × the mean tracer separation. With the calibration fixed, diluted VSFs
   fit when R_min ≳ 2 R_floor and give an F that is 4–8σ too high below it, for BitVF and REVOLVER alike.
   Rescaling full-density centres with sparse tracers reproduces the shift, which points to the cleaning rather
   than the finder (R02; standard bins, BitVF at one reconstruction).
2. **With the same cleaning, BitVF and REVOLVER give the same calibration line within errors** (BitVF at one
   reconstruction). F at b_eff σ_8 = 0.87: 1.412 ± 0.021 (BitVF) vs 1.417 ± 0.023 (REVOLVER, three samples).
   VERSUS centres need a larger F (1.58, from two samples) (R11). At full density the truth lies inside the 95 %
   region for all 13 accepted catalogues and inside the 68 % region for 8; for VERSUS and VIDE the F prior was
   fitted on the same catalogue (R12).
3. **Density sweep with BitVF at one reconstruction (superseded for BitVF).** A logistic fit to pass/fail of the
   fixed-F fit puts the failure point at ≈ 80 % of 100P for VERSUS, 49 % for BitVF, 47 % for REVOLVER and 36 % for
   VIDE 2.0; the fit form was chosen after the scan was seen (R13). Passing is not accuracy: VIDE's and REVOLVER's
   Ω_m run low (R14, R15). One dilution realisation per density suggested BitVF stays centred on the truth to
   ≈ 60 %, but with ten dilution seeds the truth is inside its 68 % region in only 9, 5 and 2 of 10 at 90, 75 and
   50 % (R15).
4. **BitVF at 50 reconstructions, the current baseline (R16).** The fixed-F fit passes for 10, 7 and 0 of 10
   dilution seeds at 90, 75 and 50 %, with a failure point near 70 % [67, 75]. The calibrated F rises with every
   10 % of haloes removed by 0.009, in all 10 dilution seeds. Reconstruction-seed scatter in Ω_m is 0.57 σ_post,
   and 4 of 10 reconstruction seeds fail the fit at full density because of a shared residual at R ≈ 22 h⁻¹Mpc
   that Vdn does not follow.
5. **What the F drift does to cosmology (R18).** Keeping F at its full-density value biases σ_8 by +4.4σ at 50 %
   density (mean over 10 dilution seeds); recalibrating F per density reduces this to +1.6σ. Ω_m is 1.7–2.8σ high
   below 90 % either way. The VSF pulls suggest a change of *shape* relative to Vdn (a deficit in the largest bin)
   that one F cannot absorb; a check at a larger R_min is running and one at a single reconstruction is planned.

| | |
|:---:|:---:|
| ![F fixed vs per-density](figures/fig_F_fixed_vs_per_density.png) | ![F vs density](figures/fig_F_vs_density_nrec50.png) |
| *R18: Ω_m, σ_8 and truth credible level per dilution seed, BitVF Nrec 50, F fixed at 100 % (blue) vs recalibrated per density (red).* | *R16: calibrated F vs halo density, BitVF Nrec 50; small squares are single dilution seeds.* |
| ![contours](figures/fig_contours_by_finder_nrec1.png) | ![VSF pulls](figures/fig_dilution_vsf_pulls.png) |
| *R14, BitVF at one reconstruction (superseded for BitVF): Ω_m–σ_8 contours vs density, one dilution seed per density.* | *R18: pulls of the diluted BitVF Nrec 50 VSF against Vdn, per density.* |

More figures and captions: [figures/README.md](figures/README.md).

**Limits to keep in mind.** All results come from one simulation box, so every test shares one realisation of
cosmic variance. Full-density calibrations are fitted on the same box they are tested on, so those anchors are
circular by construction; held-out calibrations exist only for BitVF and REVOLVER, where at least three samples
pass. The R18 anchor (reconstruction seed 42) itself fails the p ≥ 0.05 fit criterion at every cut. Nested
dilutions make neighbouring densities correlated.

## Repository layout

```
├── scripts/                 pipeline (stage map in scripts/README.md)
│   └── voidpipe/            shared package: config, fiducial cosmology, halo reader, EH98 P(k), Vdn model + MCMC engine
├── vide_pipeline/           VIDE 2.0 runner, reader, harmonised cleaning, parameter template
├── versus_pipeline/         VERSUS runner, reader, harmonised cleaning
├── sif_pipeline/            SIF/exodus runner and cleaning (set up; validated on planted-void mocks)
├── configs/                 run_config.json (single source of numbers), Aletheia-derived values, example run lists
├── tests/                   unit tests that run without data or CosmoBolognaLib, plus data-gated checks
├── figures/                 current figures
└── docs/
    ├── methods.md           pipeline and statistics, step by step
    ├── results.md           R01–R18: measured, interpretation, caveats
    ├── decisions.md         D01–D21: analysis choices and why they were made
    ├── from_thesis.md       what changed since the MSc thesis, and which thesis numbers are superseded
    └── reproducing.md       software, data layout and run order
```

## Running it

```bash
pip install -r requirements.txt
python -m pytest -q tests            # synthetic-data unit tests; no simulation data needed
```

The analysis itself needs a CosmoBolognaLib build with Python bindings (`CBL_HOME`), the void finders, and the
Aletheia halo catalogues, which are not public and are not included here. Run order and data layout are in
[docs/reproducing.md](docs/reproducing.md).

## My contributions to CosmoBolognaLib

I am listed as a contributor (voids) in the CosmoBolognaLib documentation. Items that came up in this project:

- A small bug fix in BitVF's box code (part of the void module): it crashed when a tracer sat within
  floating-point error of a grid-cell face. The fix uses
  oriented face selection with a tolerance, plus a Boost regression test. Pushed to a review branch; not yet
  merged (R05).
- Reports from testing, not code contributions: BitVF box runs ignored the user seed (already fixed on master by
  the maintainers when I found it, R01), and the Vdn size function returns wrong values at isolated points of the
  bias grid, which I work around in my own fitters (not yet reported upstream, R07).

## Acknowledgements

I thank Federico Marulli for supervising this work, Simone Sartori for BitVF and the Aletheia halo catalogues,
Sofia Contarini and Tommaso Ronconi for discussions, and Luca Palmieri for making SIF available. The Aletheia simulations are described in Esposito et al. (2024). Void modelling uses
[CosmoBolognaLib](https://github.com/federicomarulli/CosmoBolognaLib) (Marulli, Veropalumbo & Moresco 2016).

## Citing

If you use this code, please cite the repository (see [CITATION.cff](CITATION.cff)) and the finder and model
papers listed above. Contact: arunmitra777@gmail.com · [GitHub](https://github.com/stardust2443)
