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
**Status:** in progress. A lead-author paper is in preparation, so every number below is a working result.
Results that depend on settings still being revised are marked *provisional*.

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
(IDs R01–R18). The headlines:

1. **The shared cleaning has a discreteness floor.** Counting tracers to δ = −0.79 cannot return a radius below
   R_floor = (3 / 4π·0.21·n̄)^{1/3} ≈ 1.04 × the mean tracer separation. With the calibration fixed, diluted VSFs
   fit at every density when R_min ≳ 2 R_floor and are biased (F high by 4–8σ) below it, for BitVF and REVOLVER
   alike. The limit comes from the cleaning, not from the finder (R02).
2. **With the same cleaning, BitVF and REVOLVER share one calibration line.** F at b_eff σ_8 = 0.87:
   1.412 ± 0.021 (BitVF) vs 1.417 ± 0.023 (REVOLVER); VERSUS centres need a much larger F (1.58) (R11).
   At full density the truth lies inside the 95 % region for all 13 accepted catalogues and inside the 68 % region for 8 (R12).
3. **Density sweep, BitVF with one reconstruction (provisional).** Where the fixed-F VSF fit first fails:
   VERSUS at ≈ 80 % of 100P, REVOLVER ≈ 47 %, BitVF ≈ 49 %, VIDE 2.0 ≈ 36 %. Passing the fit is not the same as
   being unbiased. BitVF stays tight and centred on the truth down to ≈ 60 %. VIDE 2.0 passes to lower density
   but its Ω_m runs low, and REVOLVER's Ω_m medians sit low at every density (R13, R14).
4. **BitVF with 50 reconstructions (current baseline).** Reconstruction-seed scatter in Ω_m is 0.57 σ_post over
   10 seeds. The VSF shows a common shape residual at R ≈ 22 h⁻¹Mpc that the Vdn model does not follow (R16).
   The calibrated F rises steadily with dilution, +0.009 per 10 % removed (≈ 28σ against the dilution-seed
   scatter) (R16).
5. **What the F drift does to cosmology (R18).** Keeping F fixed at its full-density value biases σ_8 by
   +4.4σ at 50 % density (mean over 10 dilution seeds); recalibrating F per density brings this to +1.6σ. Ω_m is
   +1.7 to +2.8σ high below 90 % in both cases. The pulls show why: the diluted VSF changes *shape* relative to Vdn (too few of the largest voids), and
   no single F can absorb that.

| | |
|:---:|:---:|
| ![F fixed vs per-density](figures/fig_F_fixed_vs_per_density.png) | ![F vs density](figures/fig_F_vs_density_nrec50.png) |
| *R18: Ω_m, σ_8 and truth credible level per dilution seed, BitVF Nrec 50, F fixed at 100 % (blue) vs recalibrated per density (red).* | *R16: calibrated F vs halo density, BitVF Nrec 50; small squares are single dilution seeds.* |
| ![contours](figures/fig_contours_by_finder_nrec1.png) | ![breakpoints](figures/fig_breakpoints_nrec1.png) |
| *R14 (provisional, BitVF Nrec 1): Ω_m–σ_8 contours vs density for the four finders.* | *R13 (provisional): where each finder's fixed-calibration fit starts failing, and the selected R_min against 2 R_floor.* |

More figures and captions: [figures/README.md](figures/README.md).

**Limits to keep in mind.** All results come from one simulation box, so every test shares one realisation of
cosmic variance. The full-density calibration is fitted on the same box it is tested on, so those anchors are
circular by construction; held-out calibrations are used where four samples exist (BitVF, REVOLVER). The
BitVF results at one reconstruction (R10–R15) are being redone at 50 reconstructions.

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

## My contributions beyond the analysis

- Diagnosed a CosmoBolognaLib bug in which `BitVFbox` never passed the user seed to the optimal-transport
  reconstruction, so runs were not reproducible. The fix was already on CBL master; all catalogues were
  regenerated afterwards (R01).
- Fixed a BitVF crash when a tracer sits within floating-point error of a grid-cell face (oriented face
  selection with a tolerance, plus a Boost regression test), submitted upstream for review (R05).
- Found that CBL's Vdn size function returns wrong values at isolated points of the bias grid, and added a
  median filter in the fitters and a guard in the likelihood (R07).

## Acknowledgements

I thank Federico Marulli for supervising this work, Simone Sartori for BitVF, the Aletheia halo catalogues and
advice on its settings, Sofia Contarini for the effective-bias framework, Luca Palmieri for SIF, and Tommaso
Ronconi for discussions. The Aletheia simulations are described in Esposito et al. (2024). Void modelling uses
[CosmoBolognaLib](https://github.com/federicomarulli/CosmoBolognaLib) (Marulli, Veropalumbo & Moresco 2016).

## Citing

If you use this code, please cite the repository (see [CITATION.cff](CITATION.cff)) and the finder and model
papers listed above. Contact: arunmitra777@gmail.com · [GitHub](https://github.com/stardust2443)
