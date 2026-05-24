#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage: compare-ohhelp-performance.sh [old-ref] [new-ref] [target] [ranks]

Compare old and new OhHelp implementations by running the same MPI fpm test
target in separate git worktrees. Results are written under
working/ohhelp-performance/<timestamp>/summary.tsv.

Defaults:
  old-ref: HEAD~1
  new-ref: HEAD
  target:  test_mpi_spatial_runner
  ranks:   2

Environment:
  DRIFT_BENCH_RUNS       Repeated timed launches per ref. Defaults to 3.
  DRIFT_BENCH_WARMUP     Warmup launches per ref before timing. Defaults to 1.
  DRIFT_TSSRUN_QUEUE     Queue/partition for the MPI runner.
  DRIFT_MPI_COMPILE_RSC  Compile resources for the MPI runner.
  DRIFT_MPI_RUN_RSC      Runtime resources for the MPI runner.
  DRIFT_MPI_RUN_TIME     Runtime allocation time for the MPI runner.
USAGE
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  usage
  exit 0
fi

old_ref="${1:-HEAD~1}"
new_ref="${2:-HEAD}"
target="${3:-test_mpi_spatial_runner}"
ranks="${4:-2}"
runs="${DRIFT_BENCH_RUNS:-3}"
warmup_runs="${DRIFT_BENCH_WARMUP:-1}"

if ! [[ "$runs" =~ ^[0-9]+$ ]] || [[ "$runs" -lt 1 ]]; then
  echo "DRIFT_BENCH_RUNS must be a positive integer: $runs" >&2
  exit 2
fi
if ! [[ "$warmup_runs" =~ ^[0-9]+$ ]]; then
  echo "DRIFT_BENCH_WARMUP must be a non-negative integer: $warmup_runs" >&2
  exit 2
fi

repo="$(git rev-parse --show-toplevel)"
stamp="$(date +%Y%m%d-%H%M%S)"
bench_root="$repo/working/ohhelp-performance/$stamp"
summary="$bench_root/summary.tsv"

mkdir -p "$bench_root"
printf "label\tref\trun\tseconds\tstatus\tlog\n" > "$summary"

cleanup() {
  git -C "$repo" worktree remove --force "$bench_root/old" >/dev/null 2>&1 || true
  git -C "$repo" worktree remove --force "$bench_root/new" >/dev/null 2>&1 || true
}
trap cleanup EXIT

git -C "$repo" worktree add --detach "$bench_root/old" "$old_ref"
git -C "$repo" worktree add --detach "$bench_root/new" "$new_ref"

run_case() {
  local label="$1"
  local ref="$2"
  local worktree="$3"
  local run_id
  local log
  local status
  local start
  local end
  local seconds

  for run_id in $(seq 1 "$warmup_runs"); do
    log="$bench_root/${label}.warmup.${run_id}.log"
    if ! (
      cd "$worktree"
      DRIFT_REPO_ROOT="$worktree" .agents/skills/run-mpi-tests/scripts/run_mpi_test.sh "$target" "$ranks"
    ) >"$log" 2>&1; then
      echo "benchmark warmup failed for $label run $run_id; see $log" >&2
      return 1
    fi
  done

  for run_id in $(seq 1 "$runs"); do
    log="$bench_root/${label}.${run_id}.log"
    start="$(date +%s.%N)"
    status=0
    if ! (
      cd "$worktree"
      DRIFT_REPO_ROOT="$worktree" .agents/skills/run-mpi-tests/scripts/run_mpi_test.sh "$target" "$ranks"
    ) >"$log" 2>&1; then
      status=$?
    fi
    end="$(date +%s.%N)"
    seconds="$(awk -v start="$start" -v end="$end" 'BEGIN { printf "%.6f", end - start }')"
    printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$label" "$ref" "$run_id" "$seconds" "$status" "$log" >> "$summary"
    if [[ "$status" -ne 0 ]]; then
      echo "benchmark failed for $label run $run_id; see $log" >&2
      return "$status"
    fi
  done
}

run_case old "$old_ref" "$bench_root/old"
run_case new "$new_ref" "$bench_root/new"

echo "Wrote $summary"
awk 'BEGIN { FS=OFS="\t" }
  NR == 1 { next }
  { sum[$1] += $4; count[$1] += 1 }
  END {
    print "label", "runs", "mean_seconds"
    for (label in sum) {
      printf "%s\t%d\t%.6f\n", label, count[label], sum[label] / count[label]
    }
  }' "$summary"
