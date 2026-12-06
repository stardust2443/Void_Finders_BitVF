# vide_pipeline: VIDE 2.0 as a comparison finder

VIDE 2.0 (Sutter & Wandelt 2026, arXiv:2611.14742), `vide_public` master at commit `705dd38b`, installed in its own
Python 3.12 virtual environment (VIDE and CosmoBolognaLib are never imported in the same interpreter).

1. Run VIDE on one halo sample (inside the VIDE environment):
   `bash vide_pipeline/scripts/run_vide_sample.sh <sample>`
   This converts `data/halos/z0p00/halos_<sample>_xyz.npy` to the MultiDark text format
   (`npy_to_multidark.py`), writes the VIDE parameter file from the template in `params/`, and runs
   `prepare_simulation` and `python -m vide` in `vide_runs/<sample>/`.
2. Read, clean and bin (analysis environment, from the repository root):
   `python vide_pipeline/scripts/reader_vide.py <sample>`
   `python vide_pipeline/scripts/clean_vide.py --test-revolver`   (regression test, run once)
   `python vide_pipeline/scripts/clean_vide.py --sample <sample>`
   `python scripts/bin_cleaned_finders.py --finders vide --samples <sample>`
3. Calibrate and sample with `scripts/rmin_scan_all.py` and `scripts/run_vsf_inference.py --finder vide`.

The cleaning imports the REVOLVER functions from `scripts/clean_voids_halo_revolver.py` instead of copying them, so
VIDE and REVOLVER voids differ only in their input centres. Results: `docs/results.md` (R06, R10–R14).
