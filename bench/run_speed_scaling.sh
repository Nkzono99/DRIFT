#!/usr/bin/env bash
set -euo pipefail

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
stamp="$(date +%Y%m%d-%H%M%S)"
bench_root="${DRIFT_BENCH_ROOT:-$repo/working/bench_speed/$stamp}"
queue="${DRIFT_TSSRUN_QUEUE:?set DRIFT_TSSRUN_QUEUE to a Slurm partition}"
compile_rsc="${DRIFT_BENCH_COMPILE_RSC:-p=1:t=8:c=8:m=16G}"
run_time="${DRIFT_BENCH_RUN_TIME:-0:20:0}"
profile="${DRIFT_BENCH_PROFILE:-release}"
generator="$repo/bench/generate_synthetic_case.py"
summary="$bench_root/summary.tsv"

mkdir -p "$bench_root"
printf "case\tmpi\tthreads\tcores\treal_seconds\tstatus\truntime_total_max\tparticles_sum\tlog\n" > "$summary"

echo "[bench-speed] building drift-sim profile=$profile"
tssrun -p "$queue" -t 0:30:0 --rsc "$compile_rsc" \
  bash -lc "cd '$repo' && source env/camphor.env && ENABLE_MPI_RUNTIME=1 OPENMP=1 PROFILE='$profile' ./scripts/fpm-env.sh build"

exe=""
while IFS= read -r candidate; do
  if strings "$candidate" | awk '/MPI_Init|PMPI_Init/ { found=1 } END { exit !found }'; then
    exe="$candidate"
    break
  fi
done < <(
  find "$repo/build" -path "*/app/drift-sim" -type f -perm -111 -printf "%T@ %p\n" |
    sort -nr |
    awk '{print $2}'
)
if [[ -z "$exe" ]]; then
  echo "failed to locate MPI-enabled drift-sim executable" >&2
  exit 1
fi
echo "[bench-speed] executable=$exe"

matrix="${DRIFT_BENCH_MATRIX:-1x1:1:1:1,1,1 2x1:2:1:2,1,1 4x1:4:1:2,2,1 1x4:1:4:1,1,1 1x8:1:8:1,1,1 1x16:1:16:1,1,1 4x2:4:2:2,2,1 4x4:4:4:2,2,1 4x8:4:8:2,2,1 2x8:2:8:2,1,1}"

parse_diag="$bench_root/parse_diagnostics.py"
cat > "$parse_diag" <<'PY'
from __future__ import annotations

import sys
from pathlib import Path


def parse_one(path: Path) -> dict[str, float]:
    values: dict[str, float] = {}
    if not path.exists():
        return values
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" not in line:
            continue
        key, raw = line.split("=", 1)
        key = key.strip()
        raw = raw.strip().split(",", 1)[0]
        if key == "particle_count":
            values[key] = float(int(raw))
        elif key == "runtime_total_seconds":
            values[key] = float(raw)
    return values


def main() -> None:
    output_dir = Path(sys.argv[1])
    ranks = int(sys.argv[2])
    if ranks == 1:
        files = [output_dir / "drift_diagnostics.txt"]
    else:
        files = [output_dir / f"rank_{rank:06d}" / "drift_diagnostics.txt" for rank in range(ranks)]
    parsed = [parse_one(path) for path in files]
    runtime = max((values.get("runtime_total_seconds", 0.0) for values in parsed), default=0.0)
    particles = int(sum(values.get("particle_count", 0.0) for values in parsed))
    print(f"{runtime:.16e}\t{particles}")


if __name__ == "__main__":
    main()
PY

for entry in $matrix; do
  IFS=: read -r label mpi threads nodes <<< "$entry"
  cores=$((mpi * threads))
  case_dir="$bench_root/$label"
  log="$bench_root/$label.log"
  "$repo/.venv/bin/python" "$generator" \
    --case-dir "$case_dir" \
    --nodes "$nodes" \
    --macro-particles-per-step "${DRIFT_BENCH_MACRO_PARTICLES:-10000}" \
    --max-steps "${DRIFT_BENCH_MAX_STEPS:-100}" \
    --output-interval "${DRIFT_BENCH_OUTPUT_INTERVAL:-100000}" \
    --ohhelp-maxfrac "${DRIFT_BENCH_OHHELP_MAXFRAC:-10}" \
    --ohhelp-capacity-percent "${DRIFT_BENCH_OHHELP_CAPACITY_PERCENT:-10}" \
    --ohhelp-min-local-particles "${DRIFT_BENCH_OHHELP_MIN_LOCAL:-0}" \
    >/dev/null

  run_rsc="${DRIFT_BENCH_RUN_RSC_PREFIX:-p=1}:t=${cores}:c=${cores}:m=${DRIFT_BENCH_RUN_MEMORY:-16G}"
  echo "[bench-speed] case=$label mpi=$mpi threads=$threads nodes=$nodes"
  start="$(date +%s.%N)"
  status=0
  tssrun -p "$queue" -t "$run_time" --rsc "$run_rsc" bash -lc \
    "cd '$repo' && source env/camphor.env && export OMP_NUM_THREADS='$threads' OMP_PROC_BIND=close OMP_PLACES=cores && I_MPI_HYDRA_BOOTSTRAP=fork mpiexec -n '$mpi' '$exe' '$case_dir/drift.toml'" \
    >"$log" 2>&1 || status=$?
  end="$(date +%s.%N)"
  real_seconds="$(awk -v start="$start" -v end="$end" 'BEGIN { printf "%.6f", end - start }')"
  metrics="$("$repo/.venv/bin/python" "$parse_diag" "$case_dir/output" "$mpi")"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$label" "$mpi" "$threads" "$cores" "$real_seconds" "$status" "$metrics" "$log" >> "$summary"
  if [[ "$status" -ne 0 ]]; then
    echo "[bench-speed] failed: $label; see $log" >&2
    exit "$status"
  fi
done

echo "Wrote $summary"
"$repo/.venv/bin/python" - "$summary" <<'PY'
from __future__ import annotations

import csv
import sys
from pathlib import Path

rows = list(csv.DictReader(Path(sys.argv[1]).open(encoding="utf-8"), delimiter="\t"))
baseline = float(rows[0]["real_seconds"])
print("case\tcores\treal_seconds\tspeedup_vs_first\tefficiency")
for row in rows:
    cores = int(row["cores"])
    seconds = float(row["real_seconds"])
    speedup = baseline / seconds
    print(f"{row['case']}\t{cores}\t{seconds:.6f}\t{speedup:.6f}\t{speedup / cores:.6f}")
PY
