#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage: benchmark-mpi-scaling.sh [ranks...]

Run a drift-sim MPI scaling benchmark on one generated case per rank count.
Results are written under working/mpi-scaling/<timestamp>/summary.tsv.

Defaults:
  ranks: 1 2 4 8 16

Environment:
  DRIFT_SCALING_MODE                  strong or weak. Defaults to strong.
  DRIFT_SCALING_RUNS                  Timed launches per rank. Defaults to 3.
  DRIFT_SCALING_WARMUP                Warmup launches per rank. Defaults to 1.
  DRIFT_SCALING_MACRO_PARTICLES       Total macro_particles_per_step for strong mode,
                                      per source-owning rank for weak mode. Defaults to 4000.
  DRIFT_SCALING_MAX_STEPS             Simulation steps. Defaults to 20.
  DRIFT_SCALING_GRID                  Grid as nx,ny,nz. Defaults to 64,16,8.
  DRIFT_SCALING_SOURCE_COUNT          Release source count. Defaults to 1.
  DRIFT_SCALING_OHHELP_MAXFRAC        OhHelp load-balance threshold. Defaults to 10.
  DRIFT_SCALING_OHHELP_CAPACITY_PERCENT
                                      OhHelp local particle capacity headroom. Defaults to maxfrac.
  DRIFT_SCALING_OHHELP_MIN_LOCAL      Minimum local particle capacity. Defaults to 0.
  DRIFT_TSSRUN_QUEUE                  Queue/partition. Defaults to <queue>.
  DRIFT_MPI_COMPILE_RSC               Compile resources. Defaults to p=1:t=4:c=4:m=8G.
  DRIFT_MPI_RUN_RSC_PREFIX            Optional run resources prefix without p/t/c.
  DRIFT_MPI_RUN_TIME                  Runtime allocation time. Defaults to 0:10:0.
  DRIFT_MPI_RUN_CORES_PER_RANK        Cores per MPI rank. Defaults to 1.
  DRIFT_MPI_RUN_MEMORY_PER_RANK       Memory per MPI rank. Defaults to 8G.
  BUILD_ENV                           Build/runtime module environment. Defaults to auto.
USAGE
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  usage
  exit 0
fi

repo="$(git rev-parse --show-toplevel)"
stamp="$(date +%Y%m%d-%H%M%S)"
bench_root="$repo/working/mpi-scaling/$stamp"
summary="$bench_root/summary.tsv"
ranks=("$@")
if [[ "${#ranks[@]}" -eq 0 ]]; then
  ranks=(1 2 4 8 16)
fi

mode="${DRIFT_SCALING_MODE:-strong}"
runs="${DRIFT_SCALING_RUNS:-3}"
warmup_runs="${DRIFT_SCALING_WARMUP:-1}"
macro_particles="${DRIFT_SCALING_MACRO_PARTICLES:-4000}"
max_steps="${DRIFT_SCALING_MAX_STEPS:-20}"
grid="${DRIFT_SCALING_GRID:-64,16,8}"
source_count="${DRIFT_SCALING_SOURCE_COUNT:-1}"
ohhelp_maxfrac="${DRIFT_SCALING_OHHELP_MAXFRAC:-10}"
ohhelp_capacity_percent="${DRIFT_SCALING_OHHELP_CAPACITY_PERCENT:-$ohhelp_maxfrac}"
ohhelp_min_local="${DRIFT_SCALING_OHHELP_MIN_LOCAL:-0}"
queue="${DRIFT_TSSRUN_QUEUE:-<queue>}"
compile_rsc="${DRIFT_MPI_COMPILE_RSC:-p=1:t=4:c=4:m=8G}"
run_time="${DRIFT_MPI_RUN_TIME:-0:10:0}"
build_env="${BUILD_ENV:-auto}"
cores_per_rank="${DRIFT_MPI_RUN_CORES_PER_RANK:-1}"
memory_per_rank="${DRIFT_MPI_RUN_MEMORY_PER_RANK:-8G}"

if [[ "${build_env}" == "auto" || -z "${build_env}" ]]; then
  hostname="$(uname -n)"
  case "${hostname}" in
    camphor*) build_env="camphor" ;;
    gardenia*) build_env="gardenia" ;;
    *) build_env="native" ;;
  esac
fi
if [[ "${build_env}" != "native" && ! -f "$repo/env/${build_env}.env" ]]; then
  echo "BUILD_ENV=${build_env} has no env file: $repo/env/${build_env}.env" >&2
  exit 2
fi

case "$mode" in
  strong|weak) ;;
  *) echo "DRIFT_SCALING_MODE must be strong or weak: $mode" >&2; exit 2 ;;
esac
for value_name in runs warmup_runs macro_particles max_steps source_count ohhelp_maxfrac ohhelp_capacity_percent ohhelp_min_local cores_per_rank; do
  value="${!value_name}"
  if ! [[ "$value" =~ ^[0-9]+$ ]]; then
    echo "$value_name must be a non-negative integer: $value" >&2
    exit 2
  fi
done
if [[ "$runs" -lt 1 ]]; then
  echo "DRIFT_SCALING_RUNS must be at least 1" >&2
  exit 2
fi
if [[ "$macro_particles" -lt 1 || "$max_steps" -lt 1 || "$source_count" -lt 1 ]]; then
  echo "macro particles, max steps, and source count must be positive" >&2
  exit 2
fi
if [[ "$ohhelp_maxfrac" -lt 1 || "$ohhelp_maxfrac" -gt 100 ]]; then
  echo "DRIFT_SCALING_OHHELP_MAXFRAC must be in [1,100]: $ohhelp_maxfrac" >&2
  exit 2
fi
for rank_count in "${ranks[@]}"; do
  if ! [[ "$rank_count" =~ ^[0-9]+$ ]] || [[ "$rank_count" -lt 1 ]]; then
    echo "rank counts must be positive integers: $rank_count" >&2
    exit 2
  fi
done

mkdir -p "$bench_root"
{
  printf "mode\tranks\trun\tseconds\tstatus"
  printf "\truntime_total_max\truntime_loop_max\truntime_advance_max"
  printf "\truntime_transbound_max\truntime_output_max\tparticles_sum\tlog\n"
} > "$summary"

generator="$bench_root/generate_case.py"
cat > "$generator" <<'PY'
from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np


def write_metadata(handle: h5py.File, schema: str, product: str) -> None:
    handle.attrs["schema"] = schema
    handle.attrs["schema_version"] = "0.1.0-dev"
    handle.attrs["schema_status"] = "draft"
    handle.attrs["product"] = product
    handle.attrs["unit_system"] = "SI"


def write_field(path: Path, nx: int, ny: int, nz: int) -> None:
    x = np.arange(nx, dtype=np.float64)
    y = np.arange(ny, dtype=np.float64)
    z = np.arange(nz, dtype=np.float64)
    ex = np.zeros((nx, ny, nz), dtype=np.float64)
    ey = np.zeros_like(ex)
    ez = np.zeros_like(ex)
    ex[:] = 0.001 * x[:, None, None]
    ey[:] = 0.001 * y[None, :, None]
    with h5py.File(path, "w") as handle:
        write_metadata(handle, "drift.field_snapshot", "field_snapshot.h5")
        grid = handle.create_group("grid")
        grid.create_dataset("x", data=x)
        grid.create_dataset("y", data=y)
        grid.create_dataset("z", data=z)
        grid.create_dataset("Ex", data=ex)
        grid.create_dataset("Ey", data=ey)
        grid.create_dataset("Ez", data=ez)


def write_charging_lut(path: Path, nnode: int) -> None:
    psi = np.array([-1.0, 0.0, 1.0], dtype=np.float64)
    currents = np.zeros((nnode, psi.size), dtype=np.float64)
    currents[:, 0] = -1.0
    currents[:, 2] = 1.0
    psi_eq = np.zeros((nnode, 1), dtype=np.float64)
    tau_q = np.ones((nnode, 1), dtype=np.float64)
    with h5py.File(path, "w") as handle:
        write_metadata(handle, "drift.charging_lut", "charging_lut.h5")
        group = handle.create_group("charging_lut")
        group.create_dataset("psi_grid", data=psi)
        group.create_dataset("j_e", data=-currents)
        group.create_dataset("j_i", data=currents)
        group.create_dataset("psi_eq", data=psi_eq)
        group.create_dataset("tau_Q", data=tau_q)


def write_release(path: Path, nface: int, nx: int, ny: int, nz: int) -> None:
    face_id = np.arange(nface, dtype=np.int32)
    x = (np.arange(nface, dtype=np.float64) + 0.5) * max(1.0, nx - 2.0) / nface + 0.5
    positions = np.column_stack(
        [x, np.full(nface, 0.5 * max(1, ny - 1)), np.full(nface, 0.5 * max(1, nz - 1))]
    )
    normals = np.tile(np.array([1.0, 0.0, 0.0], dtype=np.float64), (nface, 1))
    one_face = np.ones((nface, 1), dtype=np.float64)
    with h5py.File(path, "w") as handle:
        write_metadata(handle, "drift.release_kernels", "release_kernels.h5")
        release = handle.create_group("release")
        release.create_dataset("face_id", data=face_id)
        release.create_dataset("source_position", data=positions)
        release.create_dataset("source_normal", data=normals)
        release.create_dataset("source_area", data=np.ones(nface, dtype=np.float64))
        release.create_dataset("size_bin", data=np.array([0], dtype=np.int32))
        release.create_dataset("J_emit", data=one_face)
        release.create_dataset("source_weight", data=one_face)
        release.create_dataset("launch_height", data=np.zeros((nface, 1), dtype=np.float64))
        release.create_dataset("radius", data=np.array([1.0e-6], dtype=np.float64))
        release.attrs["radius_sampling"] = "bin_center"

        reps = handle.create_group("representatives")
        reps.create_dataset("representative_id", data=np.array([0], dtype=np.int32))
        reps.create_dataset("face_id", data=np.array([0], dtype=np.int32))
        reps.create_group("velocity").create_dataset("value", data=np.array([[0.0]], dtype=np.float64))
        reps.create_group("charge").create_dataset("value", data=np.array([[0.0]], dtype=np.float64))

        assignment = handle.create_group("assignment")
        assignment.create_dataset("face_id", data=face_id)
        assignment.create_dataset("representative_id", data=np.zeros(nface, dtype=np.int32))
        assignment.create_dataset("rank", data=np.zeros(nface, dtype=np.int32))
        assignment.create_dataset("weight", data=np.ones(nface, dtype=np.float64))
        assignment.create_dataset("distance", data=np.zeros(nface, dtype=np.float64))


def write_config(
    case_dir: Path,
    ranks: int,
    macro_per_rank: int,
    max_steps: int,
    nx: int,
    ny: int,
    nz: int,
    ohhelp_maxfrac: int,
    ohhelp_capacity_percent: int,
    ohhelp_min_local: int,
) -> None:
    text = f"""[time]
dt = 0.2
max_steps = {max_steps}
output_interval = {max_steps}
[fields]
field_snapshot = "{case_dir / 'field_snapshot.h5'}"
[forces]
gravity = false
[dust]
density = 3000.0
[charging]
mode = "equilibrium"
charging_lut = "{case_dir / 'charging_lut.h5'}"
[source]
scale = 1.0
macro_particles_per_step = {macro_per_rank}
release_kernels = "{case_dir / 'release_kernels.h5'}"
[output]
directory = "{case_dir / 'output'}"
grid_shape = [{nx}, {ny}, {nz}]
[parallel]
particle_parallel = true
nodes = [{ranks}, 1, 1]
ohhelp_maxfrac = {ohhelp_maxfrac}
ohhelp_capacity_percent = {ohhelp_capacity_percent}
ohhelp_min_local_particles = {ohhelp_min_local}
"""
    (case_dir / "drift.toml").write_text(text, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--case-dir", required=True)
    parser.add_argument("--ranks", type=int, required=True)
    parser.add_argument("--mode", choices=["strong", "weak"], required=True)
    parser.add_argument("--macro-particles", type=int, required=True)
    parser.add_argument("--max-steps", type=int, required=True)
    parser.add_argument("--grid", required=True)
    parser.add_argument("--source-count", type=int, required=True)
    parser.add_argument("--ohhelp-maxfrac", type=int, required=True)
    parser.add_argument("--ohhelp-capacity-percent", type=int, required=True)
    parser.add_argument("--ohhelp-min-local", type=int, required=True)
    args = parser.parse_args()

    nx, ny, nz = [int(value) for value in args.grid.split(",")]
    if nx < args.ranks:
        raise SystemExit(f"grid nx={nx} must be >= ranks={args.ranks}")
    if args.mode == "strong":
        source_owner_count = max(1, min(args.ranks, args.source_count))
        macro_per_rank = max(1, (args.macro_particles + source_owner_count - 1) // source_owner_count)
    else:
        macro_per_rank = args.macro_particles

    case_dir = Path(args.case_dir)
    case_dir.mkdir(parents=True, exist_ok=True)
    write_field(case_dir / "field_snapshot.h5", nx, ny, nz)
    write_charging_lut(case_dir / "charging_lut.h5", nx * ny * nz)
    write_release(case_dir / "release_kernels.h5", args.source_count, nx, ny, nz)
    write_config(
        case_dir, args.ranks, macro_per_rank, args.max_steps, nx, ny, nz, args.ohhelp_maxfrac,
        args.ohhelp_capacity_percent, args.ohhelp_min_local
    )


if __name__ == "__main__":
    main()
PY

parse_diagnostics="$bench_root/parse_diagnostics.py"
cat > "$parse_diagnostics" <<'PY'
from __future__ import annotations

import sys
from pathlib import Path


KEYS = [
    "runtime_total_seconds",
    "runtime_loop_seconds",
    "runtime_advance_seconds",
    "runtime_transbound_seconds",
    "runtime_output_seconds",
]


def parse_file(path: Path) -> dict[str, float]:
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
        elif key in KEYS:
            values[key] = float(raw)
    return values


def main() -> None:
    output_dir = Path(sys.argv[1])
    rank_count = int(sys.argv[2])
    if rank_count == 1:
        files = [output_dir / "drift_diagnostics.txt"]
    else:
        files = [output_dir / f"rank_{rank:06d}" / "drift_diagnostics.txt" for rank in range(rank_count)]
    parsed = [parse_file(path) for path in files]
    particles_sum = sum(values.get("particle_count", 0.0) for values in parsed)
    maxima = [max((values.get(key, 0.0) for values in parsed), default=0.0) for key in KEYS]
    print("\t".join(f"{value:.16e}" for value in maxima), end="")
    print(f"\t{int(particles_sum)}")


if __name__ == "__main__":
    main()
PY

echo "[mpi-scaling] building MPI drift-sim"
tssrun -p "$queue" -t 0:25:0 --rsc "$compile_rsc" \
  bash -lc "cd '$repo' && BUILD_ENV='$build_env' ENABLE_MPI_RUNTIME=1 PROFILE=debug NOIPO=1 ./scripts/fpm-env.sh build"

exe=""
while IFS= read -r candidate; do
  if rg -qx "PMPI_Init|MPI_Init" < <(strings "$candidate"); then
    exe="$candidate"
    break
  fi
done < <(
  find "$repo/build" -path "*/app/drift-sim" -type f -perm -111 -printf "%T@ %p\n" |
    sort -nr |
    awk "{print \$2}"
)
if [[ -z "$exe" ]]; then
  echo "failed to locate MPI-enabled drift-sim executable" >&2
  exit 1
fi
echo "[mpi-scaling] executable=$exe"

run_case() {
  local rank_count="$1"
  local case_dir="$bench_root/ranks_${rank_count}"
  local output_dir="$case_dir/output"
  local run_id
  local timed_run
  local log
  local start
  local end
  local seconds
  local status
  local metrics
  local run_rsc

  "$repo/.venv/bin/python" "$generator" \
    --case-dir "$case_dir" \
    --ranks "$rank_count" \
    --mode "$mode" \
    --macro-particles "$macro_particles" \
    --max-steps "$max_steps" \
    --grid "$grid" \
    --source-count "$source_count" \
    --ohhelp-maxfrac "$ohhelp_maxfrac" \
    --ohhelp-capacity-percent "$ohhelp_capacity_percent" \
    --ohhelp-min-local "$ohhelp_min_local"

  run_rsc="${DRIFT_MPI_RUN_RSC_PREFIX:-}:p=${rank_count}:t=1:c=${cores_per_rank}:m=${memory_per_rank}"
  run_rsc="${run_rsc#:}"
  for run_id in $(seq 1 $((warmup_runs + runs))); do
    timed_run=$((run_id - warmup_runs))
    if [[ "$timed_run" -le 0 ]]; then
      log="$bench_root/ranks_${rank_count}.warmup.$run_id.log"
    else
      log="$bench_root/ranks_${rank_count}.${timed_run}.log"
    fi
    rm -rf "$output_dir"
    start="$(date +%s.%N)"
    status=0
    tssrun -p "$queue" -t "$run_time" --rsc "$run_rsc" -sopt srun --mpi=pmi2 bash -lc \
      "cd '$repo' && if [[ '$build_env' != native ]]; then source 'env/$build_env.env'; fi && \
      '$exe' '$case_dir/drift.toml'" \
      >"$log" 2>&1 || status=$?
    end="$(date +%s.%N)"
    seconds="$(awk -v start="$start" -v end="$end" 'BEGIN { printf "%.6f", end - start }')"
    if [[ "$timed_run" -le 0 ]]; then
      if [[ "$status" -ne 0 ]]; then
        echo "warmup failed for ranks=$rank_count; see $log" >&2
        return "$status"
      fi
      continue
    fi
    metrics="$("$repo/.venv/bin/python" "$parse_diagnostics" "$output_dir" "$rank_count")"
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$mode" "$rank_count" "$timed_run" "$seconds" "$status" "$metrics" "$log" >> "$summary"
    if [[ "$status" -ne 0 ]]; then
      echo "run failed for ranks=$rank_count run=$timed_run; see $log" >&2
      return "$status"
    fi
  done
}

for rank_count in "${ranks[@]}"; do
  echo "[mpi-scaling] ranks=$rank_count"
  run_case "$rank_count"
done

echo "Wrote $summary"
"$repo/.venv/bin/python" - "$summary" <<'PY'
from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

path = Path(sys.argv[1])
rows = list(csv.DictReader(path.open(encoding="utf-8"), delimiter="\t"))
groups: dict[int, list[float]] = defaultdict(list)
runtime_groups: dict[int, list[float]] = defaultdict(list)
for row in rows:
    rank = int(row["ranks"])
    groups[rank].append(float(row["seconds"]))
    runtime_groups[rank].append(float(row["runtime_total_max"]))
baseline_rank = min(groups)
baseline = sum(groups[baseline_rank]) / len(groups[baseline_rank])
runtime_baseline = sum(runtime_groups[baseline_rank]) / len(runtime_groups[baseline_rank])
print(
    "ranks\truns\tmean_external_seconds\texternal_speedup_vs_min_rank"
    "\tmean_runtime_total_max\truntime_total_speedup_vs_min_rank"
)
for rank in sorted(groups):
    mean = sum(groups[rank]) / len(groups[rank])
    runtime = sum(runtime_groups[rank]) / len(runtime_groups[rank])
    runtime_speedup = runtime_baseline / runtime if runtime > 0.0 else 0.0
    print(f"{rank}\t{len(groups[rank])}\t{mean:.6f}\t{baseline / mean:.6f}\t{runtime:.6f}\t{runtime_speedup:.6f}")
PY
