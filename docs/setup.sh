#!/usr/bin/env bash
# Install everything the docs site needs:
#   - mdbook           prebuilt static binary into ~/.local/bin (no Rust toolchain)
#   - nvm + Node.js    version from .nvmrc; runs check.mjs (the checks of the built site) and
#                      serve.mjs (the preview that behaves like GitHub Pages)
#   - .venv            a Python environment in this directory with Pillow, for nb2book.py
# Safe to re-run: whatever is already at the pinned version is skipped.
# Tested on Linux Mint 22.3 (x86_64).
set -euo pipefail
cd "$(dirname "$0")"

MDBOOK_VER="${MDBOOK_VER:-0.5.4}"
NVM_VER="${NVM_VER:-0.41.0}"
PYTHON="${PYTHON:-python3}"
BIN="${HOME}/.local/bin"

for tool in curl tar "$PYTHON"; do
  command -v "$tool" >/dev/null || { echo "Missing required tool: $tool  (sudo apt install $tool)" >&2; exit 1; }
done

arch="$(uname -m)"
case "$arch" in
  x86_64)  target="x86_64-unknown-linux-gnu" ;;
  aarch64) target="aarch64-unknown-linux-musl" ;;   # mdBook publishes no arm64 gnu build
  *) echo "Unsupported arch: $arch" >&2; exit 1 ;;
esac

mkdir -p "$BIN"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT

# install_bin <name> <version> <releases URL>
install_bin() {
  local name="$1" ver="$2" base="$3" have
  have="$("$BIN/$name" --version 2>/dev/null || true)"   # "mdbook v0.5.4"
  have="${have##* }"; have="${have#v}"
  if [ "$have" = "$ver" ]; then
    echo "✓ $name v$ver already installed"
    return
  fi
  echo "→ $name v$ver"
  curl -fsSL "$base/download/v$ver/$name-v$ver-$target.tar.gz" | tar -xz -C "$tmp"
  install -m 755 "$tmp/$name" "$BIN/$name"
}

install_bin mdbook "$MDBOOK_VER" "https://github.com/rust-lang/mdBook/releases"

# --- Node.js via nvm -------------------------------------------------------------------
export NVM_DIR="${NVM_DIR:-$HOME/.nvm}"
if [ -s "$NVM_DIR/nvm.sh" ]; then
  echo "✓ nvm already installed ($NVM_DIR)"
else
  echo "→ nvm v${NVM_VER}  (adds its loader lines to your shell profile)"
  mkdir -p "$NVM_DIR"
  curl -fsSL "https://raw.githubusercontent.com/nvm-sh/nvm/v${NVM_VER}/install.sh" | bash
fi

# nvm is a shell function that is not written for `set -eu`; relax those while it runs.
set +eu
# shellcheck disable=SC1091
. "$NVM_DIR/nvm.sh" --no-use
echo "→ Node.js $(cat .nvmrc) (from .nvmrc)"
nvm install            # no argument: reads the version from .nvmrc
nvm_status=$?
set -eu
[ "$nvm_status" -eq 0 ] || { echo "nvm install failed (exit $nvm_status)" >&2; exit 1; }

# --- Python environment for nb2book.py -------------------------------------------------
# One package, pinned in requirements.txt. The environment is skipped when it already
# holds exactly what requirements.txt asks for.
want="$(grep -v '^[[:space:]]*#' requirements.txt | grep -v '^[[:space:]]*$' | tr 'A-Z' 'a-z' | sort)"
have="$([ -x .venv/bin/python ] && .venv/bin/python -m pip freeze 2>/dev/null | tr 'A-Z' 'a-z' | sort || true)"
if [ -n "$want" ] && [ "$want" = "$have" ]; then
  echo "✓ .venv already holds $(echo "$want" | tr '\n' ' ')"
else
  echo "→ .venv with $(echo "$want" | tr '\n' ' ')($("$PYTHON" --version))"
  "$PYTHON" -m venv .venv || {
    echo "Could not create .venv. On Debian and Ubuntu the venv module is a package of its own:" >&2
    echo "  sudo apt install python3-venv" >&2
    exit 1
  }
  .venv/bin/python -m pip install --quiet --disable-pip-version-check -r requirements.txt
fi

case ":$PATH:" in
  *":$BIN:"*) ;;
  *) echo; echo "⚠  $BIN is not on your PATH. Add this to ~/.bashrc and open a new terminal:"
     echo "   export PATH=\"\$HOME/.local/bin:\$PATH\"" ;;
esac

echo
"$BIN/mdbook" --version
echo "node $(node --version)"
echo "$(.venv/bin/python --version), Pillow $(.venv/bin/python -c 'import PIL; print(PIL.__version__)')"
echo
echo "Done. Open a new terminal (so nvm is loaded), then:"
echo "  ./build.sh        # notebook → chapters → site in book/, then the checks"
echo "  node serve.mjs    # preview book/ the way GitHub Pages will serve it"
echo "  ./deploy.sh       # commit book/ to the branch gh-pages"
