#!/usr/bin/env bash
# Antigravity Remote Agent / Linux environment bootstrap for figure-templates
set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VENV_DIR="${FIGKIT_VENV:-$HOME/.venvs/figkit}"

echo "[env-setup] Repo: $REPO_DIR"
mkdir -p "$(dirname "$VENV_DIR")"

if command -v uv >/dev/null 2>&1; then
  [ -d "$VENV_DIR" ] || uv venv --python 3.11 "$VENV_DIR"
  uv pip install --python "$VENV_DIR/bin/python" -r "$REPO_DIR/requirements.txt" -e "$REPO_DIR"
else
  [ -d "$VENV_DIR" ] || python3 -m venv "$VENV_DIR"
  "$VENV_DIR/bin/pip" install --upgrade pip
  "$VENV_DIR/bin/pip" install -r "$REPO_DIR/requirements.txt" -e "$REPO_DIR"
fi

echo "[env-setup] Done. Activate with: source $VENV_DIR/bin/activate"
