#!/usr/bin/env bash
# Local CPU smoke test. Never submits a batch job.
set -euo pipefail
cd "$(dirname "$0")/.."
root=$PWD
mkdir -p runs
out=$(mktemp -d "$root/runs/smoke.XXXXXXXX")
echo "Output: $out"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for kind in reference optimized; do
  mkdir "$out/$kind"
  cp examples/smoke.dat "$out/$kind/hpcg.dat"
  (
    cd "$out/$kind"
    "${MPIEXEC:-mpirun}" -np 2 "$root/build/$kind/xhpcg"
    shopt -s nullglob
    reports=(HPCG-Benchmark_*.txt)
    [[ ${#reports[@]} == 1 ]] || { echo 'Expected one native report' >&2; exit 1; }
    python3 "$root/tools/report.py" --smoke "${reports[0]}"
  )
done
