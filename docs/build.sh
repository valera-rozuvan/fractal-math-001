#!/usr/bin/env bash
# Build the docs site into book/.
#
#   1. nb2book.py     ../jupyter-notebook/sheet_dynamics.ipynb → src/notebook/ (chapters, images)
#                     ../paper/sheet-dynamics.pdf              → src/paper/
#   2. mdbook build   src/ → book/   (book/ is emptied first)
#   3. check.mjs      compares the built site with what nb2book.py wrote
#
# A step that fails stops the build. Run ./setup.sh once before the first build.
set -euo pipefail
cd "$(dirname "$0")"

fail() { echo "build.sh: $1 Run ./setup.sh first." >&2; exit 1; }

[ -x .venv/bin/python ] || fail "there is no .venv in this directory."

command -v mdbook >/dev/null || PATH="$HOME/.local/bin:$PATH"
command -v mdbook >/dev/null || fail "mdbook was not found."

# nvm only loads in interactive shells; load it here when node is not on the PATH.
if ! command -v node >/dev/null; then
  export NVM_DIR="${NVM_DIR:-$HOME/.nvm}"
  if [ -s "$NVM_DIR/nvm.sh" ]; then
    set +eu
    # shellcheck disable=SC1091
    . "$NVM_DIR/nvm.sh" --no-use
    nvm use >/dev/null        # the version named in .nvmrc
    set -eu
  fi
fi
command -v node >/dev/null || fail "node was not found."

echo "→ Notebook to chapters (nb2book.py)"
.venv/bin/python nb2book.py

echo "→ mdbook build"
mdbook build

echo "→ Checks (check.mjs)"
node check.mjs
