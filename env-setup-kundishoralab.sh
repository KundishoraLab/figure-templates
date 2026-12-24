#!/usr/bin/env bash
# Unified Antigravity Remote Cloud environment bootstrap for the KundishoraLab Lab Project
# Supports: avm-spatial-tx, gotham (scPRIME), merscope-cortical-transplant, pten-organoid, and figure-templates
set -euo pipefail

FT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VENV_DIR="${KLAB_VENV:-$HOME/.venvs/kundishoralab}"

echo "[env-setup-kundishoralab] figure-templates: $FT_DIR"
mkdir -p "$(dirname "$VENV_DIR")"

# System tools for SVG/PDF rendering, figure QA, and rclone
if command -v apt-get >/dev/null 2>&1; then
  SUDO=""
  command -v sudo >/dev/null 2>&1 && [ "$(id -u)" -ne 0 ] && SUDO="sudo"
  $SUDO apt-get update -qq && $SUDO apt-get install -y -qq librsvg2-bin poppler-utils rclone >/dev/null 2>&1 || true
fi

PKGS=(
  "numpy<2.3"
  "pandas>=2.2,<3"
  "scipy>=1.11"
  "statsmodels>=0.14"
  "scikit-learn>=1.3"
  "matplotlib>=3.9"
  "seaborn>=0.13"
  "Pillow>=10"
  "anndata>=0.11"
  "scanpy>=1.10"
  "squidpy>=1.6"
  "decoupler>=2.0,<3"
  "pydeseq2>=0.4"
  "gseapy>=1.1"
  "h5py>=3.8"
  "pyarrow>=14"
  "zarr>=2.16,<3"
  "python-docx>=1.1"
  "python-pptx>=1.0"
  "openpyxl>=3.1"
  "lxml>=5.0"
  "pypdf>=4.0"
  "pyyaml>=6.0"
)

if command -v uv >/dev/null 2>&1; then
  [ -d "$VENV_DIR" ] || uv venv --seed --python 3.11 "$VENV_DIR"
  uv pip install --python "$VENV_DIR/bin/python" "${PKGS[@]}"
else
  [ -d "$VENV_DIR" ] || python3 -m venv "$VENV_DIR"
  "$VENV_DIR/bin/pip" install --upgrade pip
  "$VENV_DIR/bin/pip" install "${PKGS[@]}"
fi

# Install figure-templates editable (figurekit + hao_panels + bioicons/previews)
if [ -f "$FT_DIR/pyproject.toml" ]; then
  echo "[env-setup-kundishoralab] Installing editable figure-templates"
  "$VENV_DIR/bin/pip" install -e "$FT_DIR" --no-deps
fi

# Create convenience symlinks so per-repo scripts expecting ~/.venvs/<repo> work seamlessly
for alias_name in avm-spatial-tx gotham merscope-cortical-transplant pten-organoid; do
  [ -e "$HOME/.venvs/$alias_name" ] || ln -s "$VENV_DIR" "$HOME/.venvs/$alias_name"
done

# Install a helper to pull any KundishoraLab dataset from Backblaze B2 on demand
mkdir -p "$HOME/.local/bin"
cat > "$HOME/.local/bin/klab-sync" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
TARGET="${1:-all}"
if [ -z "${RCLONE_DATA_REMOTE:-}" ]; then
  echo "[klab-sync] RCLONE_DATA_REMOTE is not set." >&2
  exit 1
fi

sync_spatial() {
  local d="$HOME/Jonah-Keller/avm-spatial-tx"
  [ -d "$d" ] || return 0
  mkdir -p "$d/data" "$d/scratch"
  echo "[klab-sync] Syncing avm-spatial-tx (2.8 GB)..."
  rclone copy "$RCLONE_DATA_REMOTE/avm-spatial-tx/data" "$d/data" --transfers 8 --fast-list
  rclone copy "$RCLONE_DATA_REMOTE/avm-spatial-tx/scratch" "$d/scratch" --transfers 8 --fast-list
}

sync_gotham() {
  local d="$HOME/Jonah-Keller/gotham"
  [ -d "$d" ] || return 0
  mkdir -p "$d/data"
  echo "[klab-sync] Syncing gotham/scPRIME (4.4 GB)..."
  rclone copy "$RCLONE_DATA_REMOTE/gotham/data" "$d/data" --transfers 8 --fast-list
}

sync_merscope() {
  local d="$HOME/Jonah-Keller/merscope-cortical-transplant"
  [ -d "$d" ] || return 0
  mkdir -p "$d/data"
  echo "[klab-sync] Syncing merscope-cortical-transplant (2.9 GB)..."
  rclone copy "$RCLONE_DATA_REMOTE/merscope-cortical-transplant/data" "$d/data" --transfers 8 --fast-list
}

sync_pten() {
  local d="$HOME/KundishoraLab/pten-organoid"
  [ -d "$d" ] || return 0
  mkdir -p "$d/data"
  echo "[klab-sync] Syncing pten-organoid (19.0 GB)..."
  rclone copy "$RCLONE_DATA_REMOTE/pten-organoid/data" "$d/data" --transfers 8 --fast-list
}

case "$TARGET" in
  spatial|avm-spatial-tx) sync_spatial ;;
  gotham|scprime) sync_gotham ;;
  merscope) sync_merscope ;;
  pten|pten-organoid) sync_pten ;;
  fast) sync_spatial; sync_gotham; sync_merscope ;;
  all) sync_spatial; sync_gotham; sync_merscope; sync_pten ;;
  *) echo "Usage: klab-sync [spatial|gotham|merscope|pten|fast|all]" >&2; exit 2 ;;
esac
echo "[klab-sync] Done ($TARGET)."
EOF
chmod +x "$HOME/.local/bin/klab-sync"

# Auto-sync the 3 lightweight active datasets (<10 GB total) on boot; pten-organoid (19 GB) is 1 command: `klab-sync pten`
if [ -n "${RCLONE_DATA_REMOTE:-}" ] && command -v rclone >/dev/null 2>&1; then
  "$HOME/.local/bin/klab-sync" fast
fi

echo "[env-setup-kundishoralab] Done. Activate with: source $VENV_DIR/bin/activate (run ~/.local/bin/klab-sync pten if working on PTEN)."
