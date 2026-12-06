#!/bin/bash
# submit_vsf_array_packed.sh (2026-11-22): as submit_vsf_array_blades.sh, but ONE array task = ONE configuration running
# all NSEEDS seeds concurrently (cpus-per-task split evenly between them). QOS normal allows 8 running jobs per user, so
# packing the seeds of a configuration into one job multiplies throughput. Task id = run-list line (comments skipped).
# Seeds whose summary JSON exists are skipped; interrupted seeds resume from their .h5 checkpoint, so resubmitting is safe.
#   RUNS=$PWD/configs/x.txt sbatch --export=ALL --array=0-<N-1> --cpus-per-task=<C> scripts/submit_vsf_array_packed.sh
#SBATCH --job-name=vsf_pk
#SBATCH --account=astro
#SBATCH --partition=b1,b2,b3,b5
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/vsfpk_%A_%a.out
#SBATCH --error=logs/vsfpk_%A_%a.err

set -uo pipefail
module load python/3.14.3 astro/gcc/14.2.0 astro/boost/1.86.0 astro/lapack/3.11 astro/blas/3.11.0   # CBL master build env
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export CBL_HOME="${CBL_HOME:-$HOME/CosmoBolognaLib_master}"
export PYTHONPATH="$CBL_HOME/Python:${PYTHONPATH:-}"
export LD_LIBRARY_PATH="$CBL_HOME:$HOME/local/lib:${LD_LIBRARY_PATH:-}"
export VOID_BINNING="${VOID_BINNING:-half_jk125}"
export VOID_FIDUCIAL="${VOID_FIDUCIAL:-aletheia}"
PROJ="${PROJ:-$HOME/workspace/void_analysis}"; RUNS="${RUNS:?set RUNS}"; NSEEDS="${NSEEDS:-4}"
cd "$PROJ"
mapfile -t LINES < <(grep -vE '^\s*(#|$)' "$RUNS")
IDX=$SLURM_ARRAY_TASK_ID
if [ "$IDX" -ge "${#LINES[@]}" ]; then echo "task $IDX beyond run list"; exit 0; fi
ARGS="${LINES[$IDX]}"
# optional per-line binning: "BIN=<VOID_BINNING> <args>" (2026-12-03, per-sample Nrec 50 binnings)
if [[ "$ARGS" == BIN=* ]]; then B="${ARGS%% *}"; export VOID_BINNING="${B#BIN=}"; ARGS="${ARGS#* }"; fi
STEM=$(python3 scripts/run_vsf_inference.py $ARGS --print-stem)
C=$(( ${SLURM_CPUS_PER_TASK:-4} / NSEEDS )); [ "$C" -lt 1 ] && C=1
echo "task $IDX: $STEM  ($NSEEDS seeds x $C cores, $(hostname), $(date))"
for (( s=0; s<NSEEDS; s++ )); do
  if [ -f "data/mcmc_v2/${STEM}_seed${s}.json" ]; then echo "already done: seed $s"; continue; fi
  python3 -u scripts/run_vsf_inference.py $ARGS --seed "$s" --ncores "$C" > "logs/vsfpk_${STEM}_seed${s}.log" 2>&1 &
done
wait
for (( s=0; s<NSEEDS; s++ )); do [ -f "data/mcmc_v2/${STEM}_seed${s}.json" ] || echo "MISSING seed $s"; done
echo "finished $(date)"
