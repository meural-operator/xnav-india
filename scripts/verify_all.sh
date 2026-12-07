#!/usr/bin/env bash
set -euo pipefail

# End-to-end verification suite for xnav-india.

SKIP_MONTE_CARLO=0
SKIP_INSTALL=0
for arg in "$@"; do
  case "$arg" in
    --skip-monte-carlo) SKIP_MONTE_CARLO=1 ;;
    --skip-install) SKIP_INSTALL=1 ;;
    -h|--help)
      echo "Usage: $(basename "$0") [--skip-monte-carlo] [--skip-install]"
      exit 0
      ;;
    *) echo "Unknown option: $arg" >&2; exit 2 ;;
  esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
VERIFY_TMP="${VERIFY_TMP:-${TMPDIR:-/tmp}/xnav_india_verify_run}"
FRESH_PREFIX="${FRESH_PREFIX:-${TMPDIR:-/tmp}/xnav_india_fresh_install}"
PY="${PYTHON:-$(command -v python3 || command -v python || true)}"

rm -rf "${VERIFY_TMP}" "${FRESH_PREFIX}"
mkdir -p "${VERIFY_TMP}"

echo "=== [1/5] Toolchain & Environment Check ==="
rustc --version
cargo --version
echo "ROOT_DIR=${ROOT_DIR}"
echo "CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-${ROOT_DIR}/target}"

echo "=== [2/5] Formatting, Clippy, Docs, Tests & Release Build ==="
cd "${ROOT_DIR}"
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo doc --workspace --no-deps
cargo test --workspace
cargo build --release -p xnav-cli

TARGET_DIR="${CARGO_TARGET_DIR:-${ROOT_DIR}/target}"
XNAV_BIN="${TARGET_DIR}/release/xnav"
if [[ ! -x "${XNAV_BIN}" && -x "${TARGET_DIR}/release/xnav.exe" ]]; then
  XNAV_BIN="${TARGET_DIR}/release/xnav.exe"
fi
if [[ ! -x "${XNAV_BIN}" ]]; then
  echo "FAIL: Missing standalone binary at ${XNAV_BIN}" >&2
  exit 1
fi

echo "=== [3/5] Shared-Library Dependency Audit & Standalone Installer Smoke Test ==="
FORBIDDEN_LIBS='cfitsio|heasoft|glog|pil|lapack|gfortran|openssl|libssl|libcrypto'
if command -v ldd >/dev/null 2>&1; then
  LDD_OUT="$(ldd "${XNAV_BIN}" 2>&1 || true)"
  echo "${LDD_OUT}"
  if echo "${LDD_OUT}" | grep -qiE "${FORBIDDEN_LIBS}"; then
    echo "FAIL: xnav binary links forbidden external C/Fortran/OpenSSL libraries!" >&2
    exit 1
  fi
elif command -v otool >/dev/null 2>&1; then
  OTOOL_OUT="$(otool -L "${XNAV_BIN}" 2>&1 || true)"
  echo "${OTOOL_OUT}"
  if echo "${OTOOL_OUT}" | grep -qiE "${FORBIDDEN_LIBS}"; then
    echo "FAIL: xnav binary links forbidden external C/Fortran/OpenSSL libraries!" >&2
    exit 1
  fi
else
  echo "Skipping POSIX shared-library audit (neither ldd nor otool found)."
fi

if [[ "${SKIP_INSTALL}" -eq 0 ]]; then
  PREFIX="${FRESH_PREFIX}" bash "${ROOT_DIR}/scripts/install.sh" --prefix "${FRESH_PREFIX}"
fi

echo "=== [4/5] Offline CLI, GDOP, Deep-Space Simulation & Monte Carlo Checks ==="
"${XNAV_BIN}" --help >/dev/null
for sub in solve simulate monte-carlo gdop catalog ui; do
  "${XNAV_BIN}" "${sub}" --help >/dev/null
done
"${XNAV_BIN}" catalog --json > "${VERIFY_TMP}/catalog.json"
"${XNAV_BIN}" gdop --obs-sec 3600 --area-cm2 1800 --json > "${VERIFY_TMP}/gdop.json"

for sc in leo lunar aditya_l1 mars; do
  echo "--> Simulating ${sc}..."
  "${XNAV_BIN}" simulate --scenario "${sc}" --output "${VERIFY_TMP}/sim_${sc}.json"
done

if [[ "${SKIP_MONTE_CARLO}" -eq 0 ]]; then
  echo "--> Running 5-seed Mars Monte Carlo smoke check..."
  "${XNAV_BIN}" monte-carlo --scenario mars --trials 5 --output "${VERIFY_TMP}/mc_mars_5.json"
else
  echo "SKIPPED Monte Carlo check (--skip-monte-carlo)"
fi

echo "=== [5/5] Independent Verifier CLI Check ==="
if [[ -n "${PY}" ]]; then
  "${PY}" "${ROOT_DIR}/verification/verify_independent.py" --help >/dev/null
  echo "PASS: verification/verify_independent.py syntax & CLI OK."
else
  echo "SKIPPED Python verifier check (python3 not found)"
fi

echo "ALL XNAV-INDIA VERIFICATION CHECKS PASSED!"
