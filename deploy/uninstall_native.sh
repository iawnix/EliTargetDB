#!/usr/bin/env bash
# EliTargetDB v2.0.1 Safe Native Linux Uninstaller
# Usage:
#   ./deploy/uninstall_native.sh                 # Stop & remove systemd service (keeps code & user submissions)
#   ./deploy/uninstall_native.sh --remove-proxy  # Also remove Caddy / Nginx site config
#   ./deploy/uninstall_native.sh --remove-venv   # Also remove local .venv directory
#   ./deploy/uninstall_native.sh --purge-all     # Remove service, proxy config, .venv, and submissions (after backup prompt)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

REMOVE_PROXY=0
REMOVE_VENV=0
PURGE_DATA=0
FORCE=0

for arg in "$@"; do
  case "${arg}" in
    --remove-proxy) REMOVE_PROXY=1 ;;
    --remove-venv)  REMOVE_VENV=1 ;;
    --purge-all)    REMOVE_PROXY=1; REMOVE_VENV=1; PURGE_DATA=1 ;;
    -y|--yes)       FORCE=1 ;;
    -h|--help)
      sed -n '2,7p' "$0"
      exit 0
      ;;
    *)
      echo "[ERROR] Unknown option: ${arg}" >&2
      exit 1
      ;;
  esac
done

SUDO=""
if [ "$(id -u)" -ne 0 ] && command -v sudo >/dev/null 2>&1; then
  SUDO="sudo"
fi

echo "=== EliTargetDB Native Linux Uninstaller ==="
echo "Project directory: ${ROOT_DIR}"

# 1. Stop and disable systemd service if present
SERVICE_FILE="/etc/systemd/system/elitargetdb.service"
if command -v systemctl >/dev/null 2>&1; then
  if systemctl list-unit-files | grep -q "^elitargetdb\.service"; then
    echo "[1/4] Stopping and disabling systemd service 'elitargetdb'..."
    ${SUDO} systemctl stop elitargetdb || true
    ${SUDO} systemctl disable elitargetdb || true
  else
    echo "[1/4] Systemd unit 'elitargetdb.service' not active/installed."
  fi
  if [ -f "${SERVICE_FILE}" ]; then
    echo "      Removing ${SERVICE_FILE}..."
    ${SUDO} rm -f "${SERVICE_FILE}"
    ${SUDO} systemctl daemon-reload
    ${SUDO} systemctl reset-failed || true
  fi
else
  echo "[1/4] systemctl not found; skipping systemd cleanup."
fi

# Stop any stray foreground/manual uvicorn process running from this directory
if pgrep -f "uvicorn.*elitargetdb\.api\.main:app" >/dev/null 2>&1; then
  echo "      Stopping remaining EliTargetDB Uvicorn process(es)..."
  pkill -f "uvicorn.*elitargetdb\.api\.main:app" || true
fi

# 2. Optional reverse-proxy config removal (Nginx / Caddy)
if [ "${REMOVE_PROXY}" -eq 1 ]; then
  echo "[2/4] Cleaning reverse proxy configuration..."
  NGINX_CONF="/etc/nginx/conf.d/elitargetdb.conf"
  if [ -f "${NGINX_CONF}" ]; then
    ${SUDO} rm -f "${NGINX_CONF}"
    echo "      Removed ${NGINX_CONF}"
    if command -v nginx >/dev/null 2>&1 && ${SUDO} nginx -t >/dev/null 2>&1; then
      ${SUDO} systemctl reload nginx || true
    fi
  fi
  if [ -f "/etc/caddy/Caddyfile" ] && grep -q "elitargetdb" /etc/caddy/Caddyfile; then
    echo "      [INFO] /etc/caddy/Caddyfile contains 'elitargetdb' entries; please review and remove manually to avoid disturbing other sites."
  fi
else
  echo "[2/4] Keeping reverse proxy config (pass --remove-proxy to remove Nginx site config)."
fi

# 3. Optional virtual environment cleanup
if [ "${REMOVE_VENV}" -eq 1 ] && [ -d "${ROOT_DIR}/.venv" ]; then
  echo "[3/4] Removing Python virtual environment ${ROOT_DIR}/.venv..."
  rm -rf "${ROOT_DIR}/.venv"
else
  echo "[3/4] Keeping .venv (pass --remove-venv to remove)."
fi

# 4. Optional community submissions cleanup (protected by confirmation unless -y)
SUB_DIR="${ROOT_DIR}/data/submissions"
if [ "${PURGE_DATA}" -eq 1 ]; then
  if [ -d "${SUB_DIR}" ]; then
    if [ "${FORCE}" -ne 1 ]; then
      read -r -p "[4/4] Permanently delete community submissions in ${SUB_DIR}? [y/N] " ans
      case "${ans}" in
        y|Y|yes|YES) ;;
        *) echo "      Skipped deleting ${SUB_DIR}."; PURGE_DATA=0 ;;
      esac
    fi
    if [ "${PURGE_DATA}" -eq 1 ]; then
      rm -rf "${SUB_DIR}"
      echo "      Removed ${SUB_DIR}"
    fi
  fi
else
  echo "[4/4] Preserved project files and community submissions (${SUB_DIR})."
fi

echo ""
echo "[DONE] EliTargetDB service cleanup complete."
echo "       To remove the entire project directory manually, run: rm -rf \"${ROOT_DIR}\""
