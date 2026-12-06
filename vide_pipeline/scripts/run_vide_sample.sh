#!/bin/bash
# run_vide_sample.sh <sample> [halo_dir]  (2026-11-17)
# VIDE 2.0 on one Aletheia halo sample, periodic box, real space, same tracers as the other finders (.npy).
# Run INSIDE the VIDE virtual environment (VIDE 2.0 installed).
#   bash vide_pipeline/scripts/run_vide_sample.sh 75P
# Then, in the analysis environment:
#   python vide_pipeline/scripts/reader_vide.py 75P
#   python vide_pipeline/scripts/clean_vide.py --sample 75P
set -eu
S=$1; HD=${2:-z0p00}
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
W="$REPO/vide_runs/$S"; mkdir -p "$W"; cd "$W"
python "$REPO/vide_pipeline/scripts/npy_to_multidark.py" "$REPO/data/halos/$HD/halos_${S}_xyz.npy" "aletheia_${S}_z0.0.dat" 1000.0 0.3186 0.67 0.0
N=$(sed -n 5p "aletheia_${S}_z0.0.dat")
sed -e "s/aletheia_100P/aletheia_${S}/g" -e "s/^numPart = .*/numPart = $N/" "$REPO/vide_pipeline/params/aletheia_100P.py" > "aletheia_${S}.py"
grep -n -E "aletheia_|^numPart|^lbox|^omegaM|^hubble" "aletheia_${S}.py"
prepare_simulation --all --parm "aletheia_${S}.py" > prep.log 2>&1
python -m vide "aletheia_${S}/sim_ss1.0.py" 2>&1 | tee run1.log | tail -4
sed -n '/Picking winners/,$p' $(find logs -name "pruneVoids*") | head -8
