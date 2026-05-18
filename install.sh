#!/usr/bin/env bash
# Build and install the Fortran shared library used by the Python wrapper.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENV_DIR="${ROOT_DIR}/env"
LIBNAME="drift"
PACKAGE_DIR="${ROOT_DIR}/drift"
cd "${ROOT_DIR}"

detect_host_profile() {
  local host_name
  host_name="$(uname -n 2>/dev/null || true)"
  case "${host_name}" in
    camphor*) echo "camphor" ;;
    *) echo "generic" ;;
  esac
}

list_available_profiles() {
  local file
  local name
  local available=""
  for file in "${ENV_DIR}"/*.env; do
    [[ -e "${file}" ]] || continue
    name="$(basename "${file}" .env)"
    case "${name}" in
      common|template) continue ;;
    esac
    if [[ -n "${available}" ]]; then
      available="${available}, ${name}"
    else
      available="${name}"
    fi
  done
  echo "${available:-<none>}"
}

print_env_hint() {
  echo "  Available build environments: $(list_available_profiles)" >&2
  echo "  Add environment-specific compiler/module flags in env/<name>.env." >&2
  echo "  See env/README.md for the env file contract." >&2
}

load_env_file() {
  local env_file="$1"
  if [[ ! -f "${env_file}" ]]; then
    return 1
  fi
  # shellcheck disable=SC1090
  source "${env_file}"
  return 0
}

load_modules_if_requested() {
  local module_name
  if [[ "${USE_MODULES}" != "1" ]]; then
    return 0
  fi

  if ! type module >/dev/null 2>&1 && [[ -f /etc/profile.d/modules.sh ]]; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
  fi
  if ! type module >/dev/null 2>&1; then
    echo "[install.sh] warning: module command not found; continuing with current environment." >&2
    return 0
  fi

  for module_name in ${MODULES_TO_UNLOAD:-}; do
    module unload "${module_name}" >/dev/null 2>&1 || true
  done
  for module_name in ${MODULES_TO_LOAD:-}; do
    module load "${module_name}"
  done
}

find_fpm() {
  if [[ -n "${FPM:-}" ]]; then
    echo "${FPM}"
    return 0
  fi
  if [[ -x "${ROOT_DIR}/.venv/bin/fpm" ]]; then
    echo "${ROOT_DIR}/.venv/bin/fpm"
    return 0
  fi
  if [[ -x "${ROOT_DIR}/.venv/Scripts/fpm.exe" ]]; then
    echo "${ROOT_DIR}/.venv/Scripts/fpm.exe"
    return 0
  fi
  if command -v fpm >/dev/null 2>&1; then
    command -v fpm
    return 0
  fi
  return 1
}

resolve_fortran_compiler() {
  local compiler="$1"
  if command -v "${compiler}" >/dev/null 2>&1; then
    echo "${compiler}"
    return 0
  fi
  if [[ "${compiler}" != *.exe ]] && command -v "${compiler}.exe" >/dev/null 2>&1; then
    echo "${compiler}.exe"
    return 0
  fi
  return 1
}

path_for_bash() {
  local path="$1"
  case "${path}" in
    [A-Za-z]:/*|[A-Za-z]:\\*)
      if command -v wslpath >/dev/null 2>&1; then
        wslpath -u "${path}"
      else
        echo "${path}"
      fi
      ;;
    *)
      echo "${path}"
      ;;
  esac
}

setup_generic_defaults() {
  : "${USE_MODULES:=0}"
  : "${FC:=gfortran}"
  : "${FFLAGS:=-O3 -fPIC}"
  : "${SHARED_LDFLAGS:=}"
}

shared_suffix() {
  case "${FC:-} ${FPM_BIN:-}" in
    *.exe*) echo "dll"; return ;;
  esac
  case "$(uname -s)" in
    Linux*) echo "so" ;;
    Darwin*) echo "dylib" ;;
    MINGW*|MSYS*|CYGWIN*) echo "dll" ;;
    *) echo "so" ;;
  esac
}

link_shared_library() {
  local suffix="$1"
  local static_lib="${PREFIX}/lib/lib${LIBNAME}.a"
  local static_lib_fs="${PREFIX_FS}/lib/lib${LIBNAME}.a"
  local shared_lib="${PREFIX}/lib/lib${LIBNAME}.${suffix}"
  local shared_lib_fs="${PREFIX_FS}/lib/lib${LIBNAME}.${suffix}"

  if [[ ! -f "${static_lib_fs}" ]]; then
    echo "[install.sh] error: static library not found: ${static_lib}" >&2
    exit 1
  fi

  mkdir -p "${PREFIX_FS}/lib"
  case "${suffix}" in
    so)
      # shellcheck disable=SC2086
      "${FC}" -shared -o "${shared_lib}" \
        -Wl,--whole-archive "${static_lib}" -Wl,--no-whole-archive ${SHARED_LDFLAGS}
      ;;
    dylib)
      # shellcheck disable=SC2086
      "${FC}" -dynamiclib -install_name "lib${LIBNAME}.dylib" -o "${shared_lib}" \
        -Wl,-all_load "${static_lib}" -Wl,-noall_load ${SHARED_LDFLAGS}
      ;;
    dll)
      # shellcheck disable=SC2086
      "${FC}" -shared -static -o "${shared_lib}" \
        -Wl,--out-implib="${PREFIX}/lib/lib${LIBNAME}.dll.a",--export-all-symbols,--enable-auto-import,--whole-archive \
        "${static_lib}" -Wl,--no-whole-archive ${SHARED_LDFLAGS}
      ;;
    *)
      echo "[install.sh] error: unsupported shared library suffix: ${suffix}" >&2
      exit 1
      ;;
  esac
  if [[ ! -f "${shared_lib_fs}" ]]; then
    echo "[install.sh] error: shared library was not created: ${shared_lib}" >&2
    exit 1
  fi
}

if [[ -n "${BUILD_ENV:-}" && -z "${BUILD_PROFILE:-}" ]]; then
  BUILD_PROFILE="${BUILD_ENV}"
fi
: "${BUILD_PROFILE:=auto}"
REQUESTED_PROFILE="${BUILD_PROFILE}"
if [[ "${BUILD_PROFILE}" == "auto" ]]; then
  BUILD_PROFILE="$(detect_host_profile)"
fi

if [[ -f "${ENV_DIR}/common.env" ]]; then
  load_env_file "${ENV_DIR}/common.env"
fi

if ! load_env_file "${ENV_DIR}/${BUILD_PROFILE}.env"; then
  if [[ "${REQUESTED_PROFILE}" == "auto" && "${BUILD_PROFILE}" != "generic" ]]; then
    echo "[install.sh] warning: profile env not found (${BUILD_PROFILE}). Fallback to generic." >&2
    BUILD_PROFILE="generic"
    load_env_file "${ENV_DIR}/${BUILD_PROFILE}.env" || true
  elif [[ "${BUILD_PROFILE}" != "generic" ]]; then
    echo "[install.sh] error: profile env not found (${ENV_DIR}/${BUILD_PROFILE}.env)." >&2
    print_env_hint
    exit 1
  fi
fi

setup_generic_defaults

: "${PROFILE:=release}"
: "${PREFIX:=${ROOT_DIR}}"
: "${COPY_TO_PACKAGE:=1}"
PREFIX_FS="$(path_for_bash "${PREFIX}")"

load_modules_if_requested

if ! FPM_BIN="$(find_fpm)"; then
  echo "[install.sh] error: fpm not found. Install it with '.venv/Scripts/python.exe -m pip install fpm' or set FPM=/path/to/fpm." >&2
  exit 1
fi

if ! FC_BIN="$(resolve_fortran_compiler "${FC}")"; then
  echo "[install.sh] error: compiler not found: ${FC}" >&2
  exit 1
fi
FC="${FC_BIN}"

export FPM_FC="${FC}"
export FPM_FFLAGS="${FFLAGS}"
export FPM_LDFLAGS="${SHARED_LDFLAGS}"

echo "[install.sh] BUILD_PROFILE=${BUILD_PROFILE}"
echo "[install.sh] FPM=${FPM_BIN}"
echo "[install.sh] FPM_FC=${FPM_FC}"
echo "[install.sh] FPM_FFLAGS=${FPM_FFLAGS}"
echo "[install.sh] PREFIX=${PREFIX}"
echo "[install.sh] PREFIX_FS=${PREFIX_FS}"

"${FPM_BIN}" install --profile "${PROFILE}" --compiler "${FPM_FC}" --flag "${FPM_FFLAGS}" --prefix "${PREFIX}"

suffix="$(shared_suffix)"
link_shared_library "${suffix}"

if [[ "${COPY_TO_PACKAGE}" != "0" ]]; then
  mkdir -p "${PACKAGE_DIR}"
  rm -f "${PACKAGE_DIR}/lib${LIBNAME}.so" \
        "${PACKAGE_DIR}/lib${LIBNAME}.dylib" \
        "${PACKAGE_DIR}/lib${LIBNAME}.dll"
  cp "${PREFIX_FS}/lib/lib${LIBNAME}.${suffix}" "${PACKAGE_DIR}/"
  echo "[install.sh] copied: ${PACKAGE_DIR}/lib${LIBNAME}.${suffix}"
fi

echo "[install.sh] done: ${PREFIX}/lib/lib${LIBNAME}.${suffix}"
