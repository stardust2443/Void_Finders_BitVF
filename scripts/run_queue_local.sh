#!/bin/bash
# run_queue_local.sh  (MCMC engine v2, 2026-11-08)
# Runs every (configuration, seed) in a run list on this machine, P jobs at a time,
# skipping runs that already finished (their summary .json exists). Each job is
# single-core; checkpoints (.h5) let interrupted jobs resume when the queue is re-run.
#
#   scripts/run_queue_local.sh [RUN_LIST] [PARALLEL] [NSEEDS]
#   scripts/run_queue_local.sh configs/runs_baseline.txt 6 4
#
# Jobs run at low priority (nice 10), so interactive apps stay responsive. On a fanless
# MacBook Air sustained load throttles: 4-6 parallel jobs is a good balance.
set -u
cd "$(dirname "$0")/.."
RUNS="${1:-configs/runs_baseline.txt}"; P="${2:-6}"; NSEEDS="${3:-4}"
PY="${PYTHON:-python3}"
mkdir -p data/mcmc_v2/logs
JOBS=$(mktemp)
grep -v '^\s*#' "$RUNS" | grep -v '^\s*$' | while read -r line; do
  for s in $(seq 0 $((NSEEDS - 1))); do echo "$s|$line"; done
done > "$JOBS"
echo "$(wc -l < "$JOBS") jobs from $RUNS, $P at a time"
run_one() {
  seed="${1%%|*}"; args="${1#*|}"
  name=$(echo "$args" | tr -s ' -' '_' | sed 's/^_//')_seed$seed
  stem=$("$PY" scripts/run_vsf_inference.py $args --print-stem 2>/dev/null)
  if [ -n "$stem" ] && [ -f "data/mcmc_v2/${stem}_seed${seed}.json" ]; then echo "skip $name (done)"; return; fi
  # lock: never run the same (configuration, seed) twice, even from two queues
  lock="data/mcmc_v2/locks/${stem:-$name}_seed${seed}.lock"
  mkdir -p data/mcmc_v2/locks
  if ! mkdir "$lock" 2>/dev/null; then
    other=$(cat "$lock/pid" 2>/dev/null)
    if [ -n "$other" ] && kill -0 "$other" 2>/dev/null; then echo "skip $name (running in pid $other)"; return; fi
    echo "stale lock for $name (taking it over)"
  fi
  echo $$ > "$lock/pid"
  echo "start $name"
  nice -n 10 "$PY" -u scripts/run_vsf_inference.py $args --seed "$seed" > "data/mcmc_v2/logs/$name.log" 2>&1   # low priority: Mac stays responsive
  echo "end   $name (exit $?)"
  rm -f "$lock/pid"; rmdir "$lock" 2>/dev/null
}
export -f run_one; export PY
tr '\n' '\0' < "$JOBS" | xargs -0 -P "$P" -I{} bash -c 'run_one "$@"' _ {}
rm -f "$JOBS"
echo "queue finished; assess each run with scripts/assess_run.py data/mcmc_v2/<run_stem>"
