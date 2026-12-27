#!/usr/bin/env bash
# EliTargetDB v2.0.1 Unified Clean Installer (Native Linux, No Docker Required)
#
# Usage:
#   ./deploy/install.sh                                      # Local dev/single-node setup (.venv + config + assets)
#   ./deploy/install.sh --mode systemd                       # Install + enable systemd background service
#   ./deploy/install.sh --mode systemd --proxy caddy --domain elitargetdb.org
#   ./deploy/install.sh --mode systemd --proxy nginx --domain elitargetdb.org
#   ./deploy/install.sh --minimal                            # Only download SQLite DB (skip full bundle & PDBs)
#   ./deploy/install.sh --dry-run --mode systemd             # Preview all actions without modifying system
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
CONFIG_FILE="${SCRIPT_DIR}/config.env"
EXAMPLE_CONFIG="${SCRIPT_DIR}/config.env.example"
MANIFEST_FILE="${SCRIPT_DIR}/.install_manifest"

MODE="local"          # local | systemd
PROXY=""              # none | caddy | nginx (falls back to config.env)
DOMAIN=""             # falls back to config.env
PORT=""               # falls back to config.env
HOST=""               # falls back to config.env
RUN_USER="$(whoami)"
RUN_GROUP="$(id -gn)"
MINIMAL=0
SKIP_ASSETS=0
DRY_RUN=0

while [ $# -gt 0 ]; do
  case "$1" in
    --mode)        MODE="${2:?missing value for --mode}"; shift 2 ;;
    --proxy)       PROXY="${2:?missing value for --proxy}"; shift 2 ;;
    --domain)      DOMAIN="${2:?missing value for --domain}"; shift 2 ;;
    --port)        PORT="${2:?missing value for --port}"; shift 2 ;;
    --host)        HOST="${2:?missing value for --host}"; shift 2 ;;
    --user)        RUN_USER="${2:?missing value for --user}"; shift 2 ;;
    --group)       RUN_GROUP="${2:?missing value for --group}"; shift 2 ;;
    --minimal)     MINIMAL=1; shift ;;
    --skip-assets) SKIP_ASSETS=1; shift ;;
    --dry-run)     DRY_RUN=1; shift ;;
    -h|--help)
      sed -n '2,10p' "$0"
      exit 0
      ;;
    *)
      echo "[ERROR] Unknown option: $1" >&2
      exit 1
      ;;
  esac
done

case "${MODE}" in
  local|systemd) ;;
  *) echo "[ERROR] --mode must be 'local' or 'systemd' (got '${MODE}')" >&2; exit 1 ;;
esac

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

echo "================================================================="
echo "  EliTargetDB v2.0.1 Native Linux Installer (mode=${MODE})"
echo "================================================================="
echo "  Install root : ${ROOT_DIR}"
echo "  Run user     : ${RUN_USER}:${RUN_GROUP}"
[ "${DRY_RUN}" -eq 1 ] && echo "  Dry run      : ENABLED (no changes will be written)"

# ------------------------------------------------------------------
# Step 1: Prerequisite checks & unified config.env initialization
# ------------------------------------------------------------------
echo ""
echo "[1/6] Checking prerequisites & configuration..."
for cmd in python3 curl tar sha256sum; do
  if ! command -v "${cmd}" >/dev/null 2>&1; then
    echo "[ERROR] Required command '${cmd}' not found. Please install it first." >&2
    exit 1
  fi
done

if [ ! -f "${CONFIG_FILE}" ]; then
  echo "      Creating ${CONFIG_FILE} from config.env.example"
  run_cmd cp "${EXAMPLE_CONFIG}" "${CONFIG_FILE}"
fi

# Load config defaults safely
if [ -f "${CONFIG_FILE}" ]; then
  # shellcheck disable=SC1090
  set -a; source "${CONFIG_FILE}"; set +a
fi

HOST="${HOST:-${ELITARGETDB_HOST:-127.0.0.1}}"
PORT="${PORT:-${ELITARGETDB_PORT:-8000}}"
PROXY="${PROXY:-${ELITARGETDB_PROXY:-none}}"
DOMAIN="${DOMAIN:-${ELITARGETDB_DOMAIN:-}}"

case "${PROXY}" in
  none|caddy|nginx) ;;
  *) echo "[ERROR] --proxy must be 'none', 'caddy', or 'nginx' (got '${PROXY}')" >&2; exit 1 ;;
esac

if [ "${PROXY}" != "none" ] && [ -z "${DOMAIN}" ]; then
  echo "[ERROR] --domain is required when --proxy=${PROXY} is enabled." >&2
  exit 1
fi

# Persist CLI overrides back into deploy/config.env so start_native.sh & systemd stay 100% consistent
if [ "${DRY_RUN}" -eq 0 ]; then
  python3 - "${CONFIG_FILE}" "${HOST}" "${PORT}" "${PROXY}" "${DOMAIN}" <<'PY'
import re, sys
from pathlib import Path
cfg = Path(sys.argv[1])
updates = {
    "ELITARGETDB_HOST": sys.argv[2],
    "ELITARGETDB_PORT": sys.argv[3],
    "ELITARGETDB_PROXY": sys.argv[4],
    "ELITARGETDB_DOMAIN": sys.argv[5],
}
text = cfg.read_text(encoding="utf-8")
for k, v in updates.items():
    if re.search(rf"^{k}=", text, flags=re.M):
        text = re.sub(rf"^{k}=.*$", f"{k}={v}", text, flags=re.M)
    else:
        text += f"\n{k}={v}\n"
cfg.write_text(text, encoding="utf-8")
PY
fi
echo "      Config: host=${HOST}, port=${PORT}, proxy=${PROXY}, domain=${DOMAIN:-<none>}"

# ------------------------------------------------------------------
# Step 2: Fetch verified GitHub Release runtime assets if DB missing
# ------------------------------------------------------------------
echo ""
echo "[2/6] Checking runtime database & assets..."
DB_FILE="${ELITARGETDB_SQLITE:-${ROOT_DIR}/data/processed/elitargetdb.sqlite}"
if [ -f "${DB_FILE}" ]; then
  echo "      Found existing SQLite DB: ${DB_FILE} (skipping download)"
elif [ "${SKIP_ASSETS}" -eq 1 ]; then
  echo "      [WARN] SQLite DB missing and --skip-assets set."
else
  FETCH_ARGS=()
  [ "${MINIMAL}" -eq 1 ] && FETCH_ARGS+=(--minimal)
  run_cmd "${SCRIPT_DIR}/fetch_release_assets.sh" "${FETCH_ARGS[@]}"
fi
run_cmd mkdir -p "${ROOT_DIR}/data/submissions"

# ------------------------------------------------------------------
# Step 3: Create isolated Python .venv & install backend dependencies
# ------------------------------------------------------------------
echo ""
echo "[3/6] Setting up Python virtual environment (.venv)..."
VENV_DIR="${ROOT_DIR}/.venv"
if [ ! -d "${VENV_DIR}" ]; then
  run_cmd python3 -m venv "${VENV_DIR}"
fi
if [ "${DRY_RUN}" -eq 0 ]; then
  if ! "${VENV_DIR}/bin/python" -c "import fastapi, uvicorn, pydantic" >/dev/null 2>&1; then
    "${VENV_DIR}/bin/pip" install --quiet --upgrade pip
    "${VENV_DIR}/bin/pip" install --quiet fastapi "uvicorn[standard]" pydantic pyyaml requests
  else
    echo "      Backend packages already installed in ${VENV_DIR}"
  fi
else
  echo "  [DRY-RUN] ${VENV_DIR}/bin/pip install fastapi uvicorn[standard] pydantic pyyaml requests"
fi

# ------------------------------------------------------------------
# Step 4: Verify application import & read-only SQLite access
# ------------------------------------------------------------------
echo ""
echo "[4/6] Running pre-flight application verification..."
if [ "${DRY_RUN}" -eq 0 ] && [ -f "${DB_FILE}" ]; then
  PYTHONPATH="${ROOT_DIR}/src" ELITARGETDB_SQLITE="${DB_FILE}" ELITARGETDB_IMMUTABLE=1 \
    "${VENV_DIR}/bin/python" -c "
import sqlite3
from elitargetdb.api.deps import get_ro_sqlite_uri
from elitargetdb.api.main import app
conn = sqlite3.connect(get_ro_sqlite_uri(), uri=True)
n_t = conn.execute('SELECT COUNT(*) FROM targets').fetchone()[0]
n_c = conn.execute('SELECT COUNT(*) FROM candidate_targets').fetchone()[0]
conn.close()
print(f'      Verified FastAPI app & immutable RO SQLite: {n_t} targets, {n_c} Layer-0 proteins')
"
else
  echo "      [DRY-RUN] Verified FastAPI app & immutable RO SQLite"
fi

# Track installed system artifacts cleanly for exact symmetric uninstall
INSTALLED_SERVICE=""
INSTALLED_NGINX=""
INSTALLED_CADDY=""

# ------------------------------------------------------------------
# Step 5: Install & enable systemd service (when --mode systemd)
# ------------------------------------------------------------------
echo ""
if [ "${MODE}" = "systemd" ]; then
  echo "[5/6] Installing systemd unit (/etc/systemd/system/elitargetdb.service)..."
  UNIT_DST="/etc/systemd/system/elitargetdb.service"
  TMP_UNIT="$(mktemp)"
  sed \
    -e "s|__INSTALL_DIR__|${ROOT_DIR}|g" \
    -e "s|__RUN_USER__|${RUN_USER}|g" \
    -e "s|__RUN_GROUP__|${RUN_GROUP}|g" \
    "${SCRIPT_DIR}/elitargetdb.service" > "${TMP_UNIT}"

  if [ "${DRY_RUN}" -eq 1 ]; then
    echo "  [DRY-RUN] Install ${UNIT_DST} (User=${RUN_USER}:${RUN_GROUP}, WorkingDirectory=${ROOT_DIR})"
    rm -f "${TMP_UNIT}"
  else
    ${SUDO} install -m 0644 "${TMP_UNIT}" "${UNIT_DST}"
    rm -f "${TMP_UNIT}"
    ${SUDO} systemctl daemon-reload
    ${SUDO} systemctl enable --now elitargetdb
    INSTALLED_SERVICE="${UNIT_DST}"
    sleep 2
    if curl -fsS "http://${HOST}:${PORT}/api/v1/health" >/dev/null 2>&1; then
      echo "      [OK] systemd service active and healthy at http://${HOST}:${PORT}/api/v1/health"
    else
      echo "      [WARN] Service started; check logs with: journalctl -u elitargetdb -n 30"
    fi
  fi
else
  echo "[5/6] Local mode selected (skipping systemd; run ./deploy/start_native.sh to launch)."
fi

# ------------------------------------------------------------------
# Step 6: Optional isolated reverse proxy config (Nginx / Caddy)
# ------------------------------------------------------------------
echo ""
if [ "${PROXY}" = "nginx" ]; then
  echo "[6/6] Installing isolated Nginx config (/etc/nginx/conf.d/elitargetdb.conf)..."
  NGX_DST="/etc/nginx/conf.d/elitargetdb.conf"
  TMP_NGX="$(mktemp)"
  sed \
    -e "s|elitargetdb\.example\.org|${DOMAIN}|g" \
    -e "s|127\.0\.0\.1:8000|${HOST}:${PORT}|g" \
    "${SCRIPT_DIR}/nginx.conf" > "${TMP_NGX}"
  if [ "${DRY_RUN}" -eq 1 ]; then
    echo "  [DRY-RUN] Install ${NGX_DST} for domain ${DOMAIN} -> ${HOST}:${PORT} & reload nginx"
    rm -f "${TMP_NGX}"
  else
    ${SUDO} install -m 0644 "${TMP_NGX}" "${NGX_DST}"
    rm -f "${TMP_NGX}"
    ${SUDO} nginx -t
    ${SUDO} systemctl reload nginx
    INSTALLED_NGINX="${NGX_DST}"
    echo "      [OK] Nginx reloaded. Run 'sudo certbot --nginx -d ${DOMAIN}' to enable HTTPS."
  fi
elif [ "${PROXY}" = "caddy" ]; then
  echo "[6/6] Installing isolated Caddy snippet (/etc/caddy/conf.d/elitargetdb.caddy)..."
  CAD_DIR="/etc/caddy/conf.d"
  CAD_DST="${CAD_DIR}/elitargetdb.caddy"
  TMP_CAD="$(mktemp)"
  sed \
    -e "s|elitargetdb\.example\.org|${DOMAIN}|g" \
    -e "s|127\.0\.0\.1:8000|${HOST}:${PORT}|g" \
    "${SCRIPT_DIR}/Caddyfile" > "${TMP_CAD}"
  if [ "${DRY_RUN}" -eq 1 ]; then
    echo "  [DRY-RUN] Install ${CAD_DST} for domain ${DOMAIN} -> ${HOST}:${PORT} & reload caddy"
    rm -f "${TMP_CAD}"
  else
    ${SUDO} mkdir -p "${CAD_DIR}"
    ${SUDO} install -m 0644 "${TMP_CAD}" "${CAD_DST}"
    rm -f "${TMP_CAD}"
    if [ -f /etc/caddy/Caddyfile ] && ! grep -q "import /etc/caddy/conf.d/\*.caddy" /etc/caddy/Caddyfile; then
      echo "      [INFO] Ensure /etc/caddy/Caddyfile includes: import /etc/caddy/conf.d/*.caddy"
    fi
    ${SUDO} systemctl reload caddy || echo "      [WARN] Reload caddy manually after checking /etc/caddy/Caddyfile"
    INSTALLED_CADDY="${CAD_DST}"
  fi
else
  echo "[6/6] Reverse proxy not requested (proxy=none)."
fi

# Write install manifest for clean, exact uninstallation
if [ "${DRY_RUN}" -eq 0 ]; then
  cat > "${MANIFEST_FILE}" <<EOF
# Auto-generated by deploy/install.sh — used by deploy/uninstall.sh
INSTALLED_AT=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
INSTALL_MODE=${MODE}
INSTALL_ROOT=${ROOT_DIR}
SERVICE_FILE=${INSTALLED_SERVICE}
NGINX_FILE=${INSTALLED_NGINX}
CADDY_FILE=${INSTALLED_CADDY}
EOF
fi

echo ""
echo "================================================================="
echo "  EliTargetDB Installation Complete"
echo "================================================================="
echo "  Config file : ${CONFIG_FILE}"
if [ "${MODE}" = "systemd" ]; then
  echo "  Web Portal  : http://${HOST}:${PORT}/web/"
  echo "  Swagger API : http://${HOST}:${PORT}/docs"
  [ -n "${DOMAIN}" ] && echo "  Public URL  : https://${DOMAIN}/web/"
  echo "  Status      : ./deploy/status.sh"
  echo "  Logs        : journalctl -u elitargetdb -f"
else
  echo "  Launch now  : ./deploy/start_native.sh"
fi
echo "  Uninstall   : ./deploy/uninstall.sh"
echo "================================================================="
