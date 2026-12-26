#!/usr/bin/env bash
# EliTargetDB v2.0.1 Native Linux Production Launcher (No Docker required)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${ROOT_DIR}"

HOST="${ELITARGETDB_HOST:-127.0.0.1}"
PORT="${ELITARGETDB_PORT:-8000}"
WORKERS="${ELITARGETDB_WORKERS:-2}"
VENV_DIR="${ROOT_DIR}/.venv"

if [ ! -d "${VENV_DIR}" ]; then
  echo "[EliTargetDB] Creating Python virtual environment at ${VENV_DIR}..."
  python3 -m venv "${VENV_DIR}"
fi

if ! "${VENV_DIR}/bin/python" -c "import fastapi, uvicorn, pydantic" >/dev/null 2>&1; then
  echo "[EliTargetDB] Installing FastAPI/Uvicorn backend dependencies..."
  "${VENV_DIR}/bin/pip" install --upgrade pip
  "${VENV_DIR}/bin/pip" install fastapi "uvicorn[standard]" pydantic pyyaml requests
fi

DB_FILE="${ELITARGETDB_SQLITE:-${ROOT_DIR}/data/processed/elitargetdb.sqlite}"
if [ ! -f "${DB_FILE}" ]; then
  echo "[ERROR] Main SQLite database not found: ${DB_FILE}" >&2
  exit 1
fi

SUB_FILE="${ELITARGETDB_SUBMISSIONS_SQLITE:-${ROOT_DIR}/data/submissions/submissions.sqlite}"
mkdir -p "$(dirname "${SUB_FILE}")"

export PYTHONPATH="${ROOT_DIR}/src"
export ELITARGETDB_SQLITE="${DB_FILE}"
export ELITARGETDB_SUBMISSIONS_SQLITE="${SUB_FILE}"
export ELITARGETDB_IMMUTABLE="${ELITARGETDB_IMMUTABLE:-1}"

echo "[EliTargetDB] Starting FastAPI server on http://${HOST}:${PORT} (workers=${WORKERS}, immutable=${ELITARGETDB_IMMUTABLE})"
exec "${VENV_DIR}/bin/uvicorn" elitargetdb.api.main:app \
  --host "${HOST}" \
  --port "${PORT}" \
  --workers "${WORKERS}" \
  --proxy-headers \
  --forwarded-allow-ips="127.0.0.1,::1"
