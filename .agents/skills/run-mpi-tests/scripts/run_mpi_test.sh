#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage: run_mpi_test.sh <fpm-test-target> [ranks]

Compile an MPI-enabled DRIFT fpm test target under tssrun, then launch the
newest built executable with mpiexec inside a fresh tssrun allocation.

Environment:
  DRIFT_REPO_ROOT        Repository root. Defaults to git top-level.
  DRIFT_TSSRUN_QUEUE    Queue/partition. Defaults to <queue>.
  DRIFT_MPI_COMPILE_TIME  Compile allocation time. Defaults to 0:25:0.
  DRIFT_MPI_COMPILE_RSC   Compile resources. Defaults to p=1:t=4:c=4:m=8G.
  DRIFT_MPI_RUN_TIME      Runtime allocation time. Defaults to 0:10:0.
  DRIFT_MPI_RUN_RSC       Runtime resources. Defaults to p=1:t=<ranks>:c=<ranks>:m=4G.
  DRIFT_MPI_PROFILE       fpm profile. Defaults to debug.
USAGE
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  usage
  exit 0
fi

target="${1:-${DRIFT_MPI_TEST_TARGET:-}}"
ranks="${2:-${DRIFT_MPI_TEST_RANKS:-2}}"

if [[ -z "$target" ]]; then
  usage >&2
  exit 2
fi

if ! [[ "$ranks" =~ ^[0-9]+$ ]] || [[ "$ranks" -lt 1 ]]; then
  echo "ranks must be a positive integer: $ranks" >&2
  exit 2
fi

if ! command -v tssrun >/dev/null 2>&1; then
  echo "tssrun was not found; run this on the Kyoto University supercomputer frontend." >&2
  exit 127
fi

repo="${DRIFT_REPO_ROOT:-$(git rev-parse --show-toplevel)}"
queue="${DRIFT_TSSRUN_QUEUE:-<queue>}"
compile_time="${DRIFT_MPI_COMPILE_TIME:-0:25:0}"
compile_rsc="${DRIFT_MPI_COMPILE_RSC:-p=1:t=4:c=4:m=8G}"
run_time="${DRIFT_MPI_RUN_TIME:-0:10:0}"
run_rsc="${DRIFT_MPI_RUN_RSC:-p=1:t=${ranks}:c=${ranks}:m=4G}"
profile="${DRIFT_MPI_PROFILE:-debug}"

printf -v compile_inner \
  'cd %q && if [[ -f env/camphor.env ]]; then source env/camphor.env; fi && ENABLE_MPI_RUNTIME=1 PROFILE=%q NOIPO=1 ./scripts/fpm-env.sh test --target %q' \
  "$repo" "$profile" "$target"

echo "[mpi-test] compile target=$target queue=$queue rsc=$compile_rsc time=$compile_time"
set +e
tssrun -p "$queue" -t "$compile_time" --rsc "$compile_rsc" bash -lc "$compile_inner"
compile_status=$?
set -e

exe="$(
  find "$repo/build" -path "*/test/${target}" -type f -perm -111 -printf "%T@ %p\n" 2>/dev/null |
    sort -nr |
    awk 'NR==1 {first=$2; for (i=3; i<=NF; ++i) first=first " " $i; print first}'
)"

if [[ -z "$exe" ]]; then
  echo "[mpi-test] no executable was produced for target=$target" >&2
  exit "$compile_status"
fi

if command -v strings >/dev/null 2>&1; then
  if strings "$exe" | grep -q "DRIFT_ENABLE_MPI_RUNTIME is disabled"; then
    echo "[mpi-test] stale non-MPI executable: $exe" >&2
    echo "[mpi-test] rebuild with ENABLE_MPI_RUNTIME=1 before launching" >&2
    exit 1
  fi
fi

if [[ "$compile_status" -ne 0 ]]; then
  echo "[mpi-test] compile command exited with status $compile_status; continuing because executable exists."
  echo "[mpi-test] this is expected when fpm directly launches an MPI_Init test without PMI metadata."
fi

printf -v run_inner \
  'cd %q && if [[ -f env/camphor.env ]]; then source env/camphor.env; fi && I_MPI_HYDRA_BOOTSTRAP=fork mpiexec -n %q %q' \
  "$repo" "$ranks" "$exe"

echo "[mpi-test] launch ranks=$ranks queue=$queue rsc=$run_rsc time=$run_time exe=$exe"
tssrun -p "$queue" -t "$run_time" --rsc "$run_rsc" bash -lc "$run_inner"
