#!/usr/bin/env bash
# Create paper/.venv with what scripts/make_figures.py needs to import ../jupyter-notebook/sheetlib.py.
# Versions are those pinned in ../jupyter-notebook/requirements.txt (the notebook's environment); only the
# packages that sheetlib uses are installed, not the Jupyter stack.
#
# Needs python3 with the venv module (Debian/Ubuntu: apt install python3-venv).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REQ="$HERE/../jupyter-notebook/requirements.txt"
PYTHON="${PYTHON:-python3}"
WANT="numpy numba llvmlite scipy matplotlib pillow mpmath"

"$PYTHON" -m venv "$HERE/.venv"
PINS=()
for pkg in $WANT; do
  pin="$(grep -i -E "^${pkg}==" "$REQ" | head -n 1 || true)"
  PINS+=("${pin:-$pkg}")
done
echo "setup_env.sh: installing ${PINS[*]}"
"$HERE/.venv/bin/python" -m pip install --quiet --upgrade pip
if ! "$HERE/.venv/bin/python" -m pip install --quiet "${PINS[@]}"; then
  echo "setup_env.sh: a pinned version has no wheel for this Python; installing unpinned" >&2
  "$HERE/.venv/bin/python" -m pip install --quiet $WANT
fi
"$HERE/.venv/bin/python" -m pip freeze > "$HERE/.venv/installed.txt"
echo "setup_env.sh: environment ready at $HERE/.venv ($("$HERE/.venv/bin/python" --version))"
