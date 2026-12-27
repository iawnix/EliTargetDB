#!/usr/bin/env bash
# Download and verify official EliTargetDB GitHub Release runtime assets
# Usage:
#   ./deploy/fetch_release_assets.sh               # Download SQLite + full release_v1 bundle + PDB receptors
#   ./deploy/fetch_release_assets.sh --minimal     # Download SQLite DB only (smallest fast start)
#   ELITARGETDB_TAG=v2.0.1 ./deploy/fetch_release_assets.sh
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${ROOT_DIR}"

REPO="${ELITARGETDB_REPO:-iawnix/EliTargetDB}"
TAG="${ELITARGETDB_TAG:-v2.0.1}"
BASE_URL="https://github.com/${REPO}/releases/download/${TAG}"
MINIMAL=0

for arg in "$@"; do
  case "${arg}" in
    --minimal) MINIMAL=1 ;;
    -h|--help) sed -n '2,5p' "$0"; exit 0 ;;
    *) echo "[ERROR] Unknown option: ${arg}" >&2; exit 1 ;;
  esac
done

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT

ASSETS=("EliTargetDB_${TAG}_sqlite_fts5.tar.gz")
if [ "${MINIMAL}" -eq 0 ]; then
  ASSETS+=(
    "EliTargetDB_${TAG}_release_v1_2_bundle.tar.gz"
    "EliTargetDB_${TAG}_pdb_receptors.tar.gz"
  )
fi

echo "=== Fetching EliTargetDB ${TAG} assets from ${REPO} ==="
curl -fsSL "${BASE_URL}/SHA256SUMS.txt" -o "${TMP_DIR}/SHA256SUMS.txt"

for f in "${ASSETS[@]}"; do
  echo "[Downloading] ${f} ..."
  curl -fL --progress-bar "${BASE_URL}/${f}" -o "${TMP_DIR}/${f}"
  echo "[Verifying SHA-256] ${f} ..."
  (cd "${TMP_DIR}" && grep " ${f}$" SHA256SUMS.txt | sha256sum -c -)
  echo "[Extracting] ${f} -> ${ROOT_DIR} ..."
  tar -xzf "${TMP_DIR}/${f}" -C "${ROOT_DIR}"
done

mkdir -p "${ROOT_DIR}/data/submissions"
echo ""
echo "[DONE] EliTargetDB ${TAG} runtime assets verified and extracted."
echo "       Start the server with: ./deploy/start_native.sh"
