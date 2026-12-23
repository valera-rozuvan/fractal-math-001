#!/usr/bin/env bash
# Build the paper: ../jupyter-notebook/results/*.json -> numbers and chart data -> self-check -> (figures) -> LaTeX -> sheet-dynamics.pdf
#
#   ./build.sh              build the PDF (uses the figures already in figures/)
#   ./build.sh --figures    also regenerate the raster figures through sheetlib (needs .venv, see scripts/setup_env.sh)
#   ./build.sh --no-check   skip scripts/check_claims.py
#   ./build.sh --clean      delete build/ and generated/ first
#
# Nothing outside this directory is written. The repository link is read from paper.conf
# (REPO_URL, REPO_BRANCH); an environment variable of the same name overrides it.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

FIGURES=0; CHECK=1; CLEAN=0
for arg in "$@"; do
  case "$arg" in
    --figures)  FIGURES=1 ;;
    --no-check) CHECK=0 ;;
    --clean)    CLEAN=1 ;;
    -h|--help)  sed -n '2,10p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "build.sh: unknown option $arg" >&2; exit 2 ;;
  esac
done

# ---------------------------------------------------------------- configuration
conf() {  # conf KEY: the environment wins over paper.conf
  local key="$1" val="${!1:-}"
  if [ -z "$val" ]; then
    val="$(sed -n "s/^${key}=//p" paper.conf | tail -n 1)"
  fi
  printf '%s' "$val"
}
REPO_URL="$(conf REPO_URL)"; REPO_URL="${REPO_URL%/}"
REPO_BRANCH="$(conf REPO_BRANCH)"; REPO_BRANCH="${REPO_BRANCH:-main}"
[ -n "$REPO_URL" ] || { echo "build.sh: REPO_URL is empty (paper.conf)" >&2; exit 2; }

PYTHON="${PYTHON:-python3}"
command -v "$PYTHON" >/dev/null || { echo "build.sh: python3 not found" >&2; exit 2; }

[ "$CLEAN" = 1 ] && rm -rf build generated
mkdir -p build generated

# The revision the PDF is built from, if this is a git checkout.
REVISION="$(git -C "$HERE/.." rev-parse --short HEAD 2>/dev/null || true)"
REVISION="${REVISION:-unknown}"

# ---------------------------------------------------------------- 1. the link, in one generated file
cat > generated/meta-repo.tex <<EOF
% Written by build.sh from paper.conf. Do not edit.
\\newcommand{\\repourl}{${REPO_URL}}
\\newcommand{\\repobranch}{${REPO_BRANCH}}
\\newcommand{\\reporevision}{${REVISION}}
\\newcommand{\\repolink}{\\href{${REPO_URL}}{\\nolinkurl{${REPO_URL}}}}
\\newcommand{\\repofile}[1]{\\href{${REPO_URL}/blob/${REPO_BRANCH}/#1}{\\code{#1}}}
EOF
cat > generated/repo.bib <<EOF
% Written by build.sh from paper.conf. Do not edit.
@misc{repo,
  author       = {Rozuvan, Valera},
  title        = {Sheet dynamics: notebook, library, results and renders},
  year         = {2026},
  howpublished = {\\url{${REPO_URL}}},
  note         = {Revision ${REVISION}}
}
EOF

# ---------------------------------------------------------------- 2. numbers and chart data from ../jupyter-notebook/results
"$PYTHON" scripts/gen_numbers.py

# ---------------------------------------------------------------- 3. the closed-form statements, checked numerically
if [ "$CHECK" = 1 ]; then
  "$PYTHON" scripts/check_claims.py
fi

# ---------------------------------------------------------------- 4. raster figures (optional)
if [ "$FIGURES" = 1 ]; then
  [ -x .venv/bin/python ] || bash scripts/setup_env.sh
  NUMBA_CACHE_DIR="$HERE/.cache/numba" PYTHONPYCACHEPREFIX="$HERE/.cache/pyc" MPLCONFIGDIR="$HERE/.cache/mpl" \
    MPLBACKEND=Agg .venv/bin/python scripts/make_figures.py
fi
MISSING="$("$PYTHON" scripts/list_figures.py --missing)"
if [ -n "$MISSING" ]; then
  echo "build.sh: figure files are missing; run ./build.sh --figures" >&2
  echo "$MISSING" >&2
  exit 1
fi

# ---------------------------------------------------------------- 5. LaTeX
if command -v latexmk >/dev/null && command -v pdflatex >/dev/null; then
  latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error -outdir=build paper.tex
elif command -v pdflatex >/dev/null; then
  run() { pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=build paper.tex; }
  run; (cd build && BIBINPUTS="..:" BSTINPUTS="..:" bibtex paper); run; run
elif command -v tectonic >/dev/null; then
  tectonic --keep-logs --keep-intermediates --outdir build paper.tex
else
  echo "build.sh: no LaTeX engine found (latexmk + pdflatex, pdflatex, or tectonic)" >&2
  exit 2
fi

# ---------------------------------------------------------------- 6. the log must be clean of unresolved names
if grep -E -n "LaTeX Warning: (Reference|Citation) .* undefined|There were undefined (references|citations)|Unknown result key" build/paper.log; then
  echo "build.sh: unresolved references, citations or result keys (see above)" >&2
  exit 1
fi

cp build/paper.pdf sheet-dynamics.pdf
echo "build.sh: wrote $HERE/sheet-dynamics.pdf (repository: ${REPO_URL}, revision ${REVISION})"
