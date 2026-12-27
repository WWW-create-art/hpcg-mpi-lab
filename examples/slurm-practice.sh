#!/usr/bin/env bash
# Example for a PRE-ALLOCATED five-node Slurm job. No sbatch or judge interface.
set -euo pipefail
[[ ${SLURM_JOB_ID:-} && ${SLURM_JOB_PARTITION:-} == ASC &&
   ${SLURM_JOB_NUM_NODES:-} == 5 && ${SLURM_NTASKS:-} == 160 &&
   ${SLURM_CPUS_PER_TASK:-1} == 1 ]] || {
  echo 'An existing ASC allocation with 5 nodes and 160 single-thread tasks is required.' >&2
  exit 2
}
case "${1:-}" in
  short|long) mode=$1 ;;
  *) echo 'Choose short or long explicitly.' >&2; exit 2 ;;
esac
base=$(cd "$(dirname "$0")/.." && pwd)
bin="$base/build/optimized/xhpcg"
test -x "$bin"
umask 077
mkdir -p "$base/runs"
out=$(mktemp -d "$base/runs/${mode}.${SLURM_JOB_ID}.XXXXXXXX")
cd "$out"
echo "Run directory: $PWD"
if [[ $mode == short ]]; then
  sed '4s/^1960$/35/' "$base/examples/long.dat" >hpcg.dat
else
  cp "$base/examples/long.dat" hpcg.dat
fi
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
srun --mpi=pmix --kill-on-bad-exit=1 --distribution=block:block --cpu-bind=verbose,cores \
  --ntasks=160 --ntasks-per-node=32 --cpus-per-task=1 "$bin" 2>stderr.log | tee stdout.log
shopt -s nullglob
reports=(HPCG-Benchmark_*.txt)
[[ ${#reports[@]} == 1 ]] || { echo 'Expected exactly one HPCG report' >&2; exit 1; }
args=()
if [[ $mode == long ]]; then args+=(--long); fi
python3 "$base/tools/report.py" "${args[@]}" "${reports[0]}"
