#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "usage: scripts/fpm-env.sh <fpm-action> [fpm args...]" >&2
  exit 2
fi

action="$1"
shift

# fpm (0.12) skips a target whose source digest matches its build/**/*.digest
# unless one of its dependencies is rebuilt in the same run. A run that fails or
# is killed midway has already refreshed some modules, so their unchanged
# dependents would keep the old .mod interface and derived-type layout in every
# later run. Leave a marker while fpm runs; when a previous run left it behind,
# delete the digests written since then so fpm recompiles those targets and
# propagates to their dependents. A failing `fpm test`/`fpm run` payload also
# leaves the marker, which only costs recompiling what that run compiled.
fpm_stale_guard_run() {
  local marker="build/.fpm-run-unfinished" status
  mkdir -p build
  if [ -e "$marker" ]; then
    echo "[fpm-stale-guard] Previous fpm run did not finish; invalidating the objects it refreshed."
    find build -name '*.digest' -newer "$marker" -delete
  fi
  # Backdate the marker so digests written in the same timestamp tick count as newer.
  touch -d "@$(($(date +%s) - 2))" "$marker"
  "$@"
  status=$?
  if [ "$status" -eq 0 ]; then
    rm -f "$marker"
  fi
  return "$status"
}

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build_env="${BUILD_ENV:-auto}"

if [[ "${build_env}" == "auto" || -z "${build_env}" ]]; then
  hostname="$(uname -n)"
  case "${hostname}" in
    camphor*) build_env="camphor" ;;
    gardenia*) build_env="gardenia" ;;
    *) build_env="native" ;;
  esac
fi

if [[ "${build_env}" != "native" ]]; then
  env_file="${repo_root}/env/${build_env}.env"
  if [[ ! -f "${env_file}" ]]; then
    echo "ERROR: build environment '${build_env}' has no env file: ${env_file}" >&2
    exit 1
  fi
  # shellcheck source=/dev/null
  source "${env_file}"
fi

enable_mpi_runtime="${ENABLE_MPI_RUNTIME:-auto}"
if [[ "${enable_mpi_runtime}" == "auto" ]]; then
  if [[ "${build_env}" == "native" ]]; then
    enable_mpi_runtime="0"
  else
    enable_mpi_runtime="1"
  fi
fi

FFLAGS="${FFLAGS:-} ${HDF5_FFLAGS:-}"
CFLAGS="${CFLAGS:-}"
# ohhelp2 keeps Level 4 sources under fpm compile coverage even though DRIFT uses
# Level 3 APIs. The Level 4 sources require this macro for their shared symbols.
case " ${CFLAGS} " in
  *" -DOH_LIB_LEVEL_4S "*) ;;
  *) CFLAGS="${CFLAGS} -DOH_LIB_LEVEL_4S" ;;
esac
LDFLAGS="${LDFLAGS:-} ${HDF5_LDFLAGS:- -lhdf5_fortran -lhdf5}"
if [[ "${enable_mpi_runtime}" == "1" || "${enable_mpi_runtime}" == "true" || "${enable_mpi_runtime}" == "yes" ]]; then
  FFLAGS="${FFLAGS:-} -DDRIFT_ENABLE_MPI_RUNTIME"
  FFLAGS="${FFLAGS:-} -DDRIFT_ENABLE_MPI_HDF5"
fi

openmp="${OPENMP:-0}"
if [[ "${openmp}" == "1" || "${openmp}" == "true" || "${openmp}" == "yes" ]]; then
  fc_name="${FC:-${FPM_FC:-}}"
  case "${fc_name}" in
    *ifort*|*ifx*)
      openmp_flag="-qopenmp"
      ;;
    *)
      openmp_flag="-fopenmp"
      ;;
  esac
  FFLAGS="${FFLAGS:-} ${openmp_flag}"
  LDFLAGS="${LDFLAGS:-} ${openmp_flag}"
fi

if [[ -n "${CC:-}" ]]; then export FPM_CC="${FPM_CC:-${CC}}"; fi
if [[ -n "${CXX:-}" ]]; then export FPM_CXX="${FPM_CXX:-${CXX}}"; fi
if [[ -n "${FC:-}" ]]; then export FPM_FC="${FPM_FC:-${FC}}"; fi
if [[ -n "${CFLAGS:-}" ]]; then export FPM_CFLAGS="${FPM_CFLAGS:-${CFLAGS}}"; fi
if [[ -n "${CXXFLAGS:-}" ]]; then export FPM_CXXFLAGS="${FPM_CXXFLAGS:-${CXXFLAGS}}"; fi
if [[ -n "${FFLAGS:-}" ]]; then export FPM_FFLAGS="${FPM_FFLAGS:-${FFLAGS}}"; fi
if [[ -n "${LDFLAGS:-}" ]]; then export FPM_LDFLAGS="${FPM_LDFLAGS:-${LDFLAGS}}"; fi

fpm_bin="${FPM:-fpm}"
profile="${PROFILE:-}"

args=("${action}")
if [[ -n "${profile}" ]]; then
  args+=(--profile "${profile}")
fi
args+=("$@")

echo "[fpm-env] BUILD_ENV=${build_env}"
echo "[fpm-env] HDF5=required"
echo "[fpm-env] ENABLE_MPI_RUNTIME=${enable_mpi_runtime}"
echo "[fpm-env] OPENMP=${openmp}"
if [[ -n "${FPM_FC:-}" ]]; then echo "[fpm-env] FPM_FC=${FPM_FC}"; fi
if [[ -n "${FPM_FFLAGS:-}" ]]; then echo "[fpm-env] FPM_FFLAGS=${FPM_FFLAGS}"; fi
if [[ -n "${FPM_LDFLAGS:-}" ]]; then echo "[fpm-env] FPM_LDFLAGS=${FPM_LDFLAGS}"; fi

fpm_stale_guard_run "${fpm_bin}" "${args[@]}"

if [[ "${OPTREPORT:-}" == "1" ]]; then
  optreport_dir="${OPTREPORT_DIR:-build/opt-report}"
  mkdir -p "${optreport_dir}"
  report_count=0
  while IFS= read -r -d '' report_file; do
    rel_path="${report_file#build/}"
    dest_path="${optreport_dir}/${rel_path}"
    mkdir -p "$(dirname "${dest_path}")"
    cp "${report_file}" "${dest_path}"
    report_count=$((report_count + 1))
  done < <(find build -type f -name '*.optrpt' -not -path "${optreport_dir}/*" -print0 2>/dev/null)
  echo "[fpm-env] Collected ${report_count} optimization reports under ${optreport_dir}"
fi
