#!/usr/bin/env bash
# EliTargetDB v2.0.1 Clean Symmetric Uninstaller
# Reads deploy/.install_manifest so ONLY files installed by EliTargetDB are removed.
#
# Usage:
#   ./deploy/uninstall.sh                 # Default: stop/remove systemd + proxy snippet (keeps .venv, config & data)
#   ./deploy/uninstall.sh --remove-venv   # Also remove .venv virtual environment
#   ./deploy/uninstall.sh --remove-config # Also remove deploy/config.env
#   ./deploy/uninstall.sh --purge-all     # Remove everything above + data/submissions (asks confirmation unless -y)
#   ./deploy/uninstall.sh --dry-run       # Preview uninstall actions without modifying anything
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
MANIFEST_FILE="${SCRIPT_DIR}/.install_manifest"

REMOVE_VENV=0
REMOVE_CONFIG=0
PURGE_DATA=0
FORCE=0
DRY_RUN=0

for arg in "$@"; do
  case "${arg}" in
    --remove-venv)   REMOVE_VENV=1 ;;
    --remove-config) REMOVE_CONFIG=1 ;;
    --purge-all)     REMOVE_VENV=1; REMOVE_CONFIG=1; PURGE_DATA=1 ;;
    -y|--yes)        FORCE=1 ;;
    --dry-run)       DRY_RUN=1 ;;
    -h|--help)
      sed -n '2,10p' "$0"
      exit 0
      ;;
    *)
      echo "[ERROR] Unknown option: ${arg}" >&2
      exit 1
      ;;
  esac
done

run_cmd() {
  if [ "${DRY_RUN}" -eq 1 ]; then
    echo "  [DRY-RUN] $*"
  else
    "$@"
  fi
}

SUDO=""
if [ "$(id -u)" -ne 0 ] && command -v sudo >/dev/null 2>&1; then
  SUDO="sudo"
fi

# Load recorded install manifest if present
SERVICE_FILE="/etc/systemd/system/elitargetdb.service"
NGINX_FILE="/etc/nginx/conf.d/elitargetdb.conf"
CADDY_FILE="/etc/caddy/conf.d/elitargetdb.caddy"
if [ -f "${MANIFEST_FILE}" ]; then
  # shellcheck disable=SC1090
  source "${MANIFEST_FILE}"
  SERVICE_FILE="${SERVICE_FILE:-/etc/systemd/system/elitargetdb.service}"
  NGINX_FILE="${NGINX_FILE:-/etc/nginx/conf.d/elitargetdb.conf}"
  CADDY_FILE="${CADDY_FILE:-/etc/caddy/conf.d/elitargetdb.caddy}"
fi

echo "================================================================="
echo "  EliTargetDB v2.0.1 Clean Uninstaller"
echo "================================================================="
echo "  Project dir : ${ROOT_DIR}"
[ "${DRY_RUN}" -eq 1 ] && echo "  Dry run     : ENABLED (no changes will be made)"

# 1. Stop & remove systemd service + any stray EliTargetDB uvicorn process
echo ""
echo "[1/5] Stopping service & removing systemd unit..."
if command -v systemctl >/dev/null 2>&1; then
  if systemctl list-unit-files 2>/dev/null | grep -q "^elitargetdb\.service"; then
    run_cmd ${SUDO} systemctl stop elitargetdb || true
    run_cmd ${SUDO} systemctl disable elitargetdb || true
  fi
  if [ -n "${SERVICE_FILE}" ] && [ -f "${SERVICE_FILE}" ]; then
    echo "      Removing ${SERVICE_FILE}"
    run_cmd ${SUDO} rm -f "${SERVICE_FILE}"
    run_cmd ${SUDO} systemctl daemon-reload
    run_cmd ${SUDO} systemctl reset-failed || true
  else
    echo "      No systemd unit found at ${SERVICE_FILE}"
  fi
fi

if pgrep -f "uvicorn.*elitargetdb\.api\.main:app" >/dev/null 2>&1; then
  echo "      Stopping running EliTargetDB Uvicorn process(es)..."
  run_cmd pkill -f "uvicorn.*elitargetdb\.api\.main:app" || true
fi

# 2. Remove ONLY EliTargetDB's isolated Nginx / Caddy config files
echo ""
echo "[2/5] Removing EliTargetDB reverse proxy configs (if installed)..."
PROXY_CLEANED=0
if [ -n "${NGINX_FILE}" ] && [ -f "${NGINX_FILE}" ]; then
  echo "      Removing ${NGINX_FILE}"
  run_cmd ${SUDO} rm -f "${NGINX_FILE}"
  if command -v nginx >/dev/null 2>&1 && [ "${DRY_RUN}" -eq 0 ]; then
    ${SUDO} nginx -t >/dev/null 2>&1 && ${SUDO} systemctl reload nginx || true
  fi
  PROXY_CLEANED=1
fi
if [ -n "${CADDY_FILE}" ] && [ -f "${CADDY_FILE}" ]; then
  echo "      Removing ${CADDY_FILE}"
  run_cmd ${SUDO} rm -f "${CADDY_FILE}"
  if command -v caddy >/dev/null 2>&1 && [ "${DRY_RUN}" -eq 0 ]; then
    ${SUDO} systemctl reload caddy || true
  fi
  PROXY_CLEANED=1
fi
[ "${PROXY_CLEANED}" -eq 0 ] && echo "      No isolated Nginx/Caddy config found."

# 3. Optional .venv cleanup
echo ""
echo "[3/5] Virtual environment (.venv)..."
if [ "${REMOVE_VENV}" -eq 1 ] && [ -d "${ROOT_DIR}/.venv" ]; then
  echo "      Removing ${ROOT_DIR}/.venv"
  run_cmd rm -rf "${ROOT_DIR}/.venv"
else
  echo "      Preserved .venv (pass --remove-venv to remove)"
fi

# 4. Optional local config.env cleanup
echo ""
echo "[4/5] Local configuration (deploy/config.env)..."
if [ "${REMOVE_CONFIG}" -eq 1 ] && [ -f "${SCRIPT_DIR}/config.env" ]; then
  echo "      Removing ${SCRIPT_DIR}/config.env"
  run_cmd rm -f "${SCRIPT_DIR}/config.env"
else
  echo "      Preserved deploy/config.env (pass --remove-config to remove)"
fi

# 5. Optional submissions data cleanup (with interactive safety guard)
echo ""
echo "[5/5] Community submissions data (data/submissions)..."
SUB_DIR="${ROOT_DIR}/data/submissions"
if [ "${PURGE_DATA}" -eq 1 ] && [ -d "${SUB_DIR}" ]; then
  DO_DELETE=1
  if [ "${FORCE}" -ne 1 ] && [ "${DRY_RUN}" -eq 0 ]; then
    read -r -p "      Permanently delete ${SUB_DIR}? [y/N] " ans
    case "${ans}" in
      y|Y|yes|YES) ;;
      *) echo "      Skipped deleting ${SUB_DIR}."; DO_DELETE=0 ;;
    esac
  fi
  if [ "${DO_DELETE}" -eq 1 ]; then
    echo "      Removing ${SUB_DIR}"
    run_cmd rm -rf "${SUB_DIR}"
  fi
else
  echo "      Preserved ${SUB_DIR} (pass --purge-all to remove)"
fi

if [ -f "${MANIFEST_FILE}" ]; then
  run_cmd rm -f "${MANIFEST_FILE}"
fi

echo ""
echo "================================================================="
echo "  EliTargetDB Uninstall Complete (zero leftover service files)"
echo "  To remove the repository folder completely, run:"
echo "    rm -rf \"${ROOT_DIR}\""
echo "================================================================="
