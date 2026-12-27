#!/usr/bin/env bash
# EliTargetDB v2.0.1 Quick Operational Status & Health Check
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
CONFIG_FILE="${SCRIPT_DIR}/config.env"

if [ -f "${CONFIG_FILE}" ]; then
  # shellcheck disable=SC1090
  set -a; source "${CONFIG_FILE}"; set +a
fi

HOST="${ELITARGETDB_HOST:-127.0.0.1}"
PORT="${ELITARGETDB_PORT:-8000}"
DB_FILE="${ELITARGETDB_SQLITE:-${ROOT_DIR}/data/processed/elitargetdb.sqlite}"
SUB_FILE="${ELITARGETDB_SUBMISSIONS_SQLITE:-${ROOT_DIR}/data/submissions/submissions.sqlite}"

echo "=== EliTargetDB Runtime Status ==="
echo "  Root dir    : ${ROOT_DIR}"
echo "  Config file : $([ -f "${CONFIG_FILE}" ] && echo "${CONFIG_FILE}" || echo "defaults (no config.env)")"
echo "  Endpoint    : http://${HOST}:${PORT}"

if command -v systemctl >/dev/null 2>&1 && systemctl list-unit-files 2>/dev/null | grep -q "^elitargetdb\.service"; then
  echo "  Systemd     : $(systemctl is-active elitargetdb 2>/dev/null || echo inactive) (enabled: $(systemctl is-enabled elitargetdb 2>/dev/null || echo no))"
else
  if pgrep -f "uvicorn.*elitargetdb\.api\.main:app" >/dev/null 2>&1; then
    echo "  Process     : running (manual/foreground uvicorn)"
  else
    echo "  Process     : stopped"
  fi
fi

if [ -f "${DB_FILE}" ]; then
  echo "  Main SQLite : $(du -h "${DB_FILE}" | awk '{print $1}') (${DB_FILE})"
else
  echo "  Main SQLite : MISSING (${DB_FILE})"
fi

if [ -f "${SUB_FILE}" ]; then
  echo "  Submissions : $(du -h "${SUB_FILE}" | awk '{print $1}') (${SUB_FILE})"
else
  echo "  Submissions : none yet"
fi

echo -n "  API Health  : "
if curl -fsS --max-time 3 "http://${HOST}:${PORT}/api/v1/health" 2>/dev/null; then
  echo ""
else
  echo "UNREACHABLE"
fi
