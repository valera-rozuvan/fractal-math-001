#!/usr/bin/env bash
# Publish the docs site: build it, then commit the built files to the branch gh-pages.
#
#   ./deploy.sh             build, check, commit the site to the local branch gh-pages
#   ./deploy.sh <remote>    the same, then `git push <remote> gh-pages`
#
# GitHub Pages serves that branch (on GitHub: Settings → Pages → Deploy from a branch →
# gh-pages → / (root)). The branch holds the built site and nothing else; it shares no
# history with main.
#
# The commit is made with git plumbing and a temporary index. No branch is checked out, and
# the working tree and the index of the branch you are on stay exactly as they are.
set -euo pipefail
cd "$(dirname "$0")"

BRANCH="gh-pages"
MESSAGE="publish docs"     # the whole commit message, one line
remote="${1:-}"

case "$remote" in
  -h|--help) sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
  -*) echo "deploy.sh: unknown option: $remote  (./deploy.sh --help)" >&2; exit 2 ;;
esac
if [ -n "$remote" ] && ! git remote get-url "$remote" >/dev/null 2>&1; then
  echo "deploy.sh: there is no git remote named '$remote'. \`git remote -v\` lists them." >&2
  exit 2
fi
if git worktree list --porcelain | grep -qx "branch refs/heads/$BRANCH"; then
  echo "deploy.sh: the branch $BRANCH is checked out in a working tree. Switch that tree to" >&2
  echo "           another branch first: this script moves $BRANCH without checking it out." >&2
  exit 1
fi

# --- Build. build.sh ends with check.mjs, which also refuses a live-reload build. ---------
./build.sh

out="$(pwd)/book"
touch "$out/.nojekyll"     # mdBook writes it; without it GitHub Pages would run Jekyll

git_dir="$(git rev-parse --absolute-git-dir)"
source_branch="$(git rev-parse --abbrev-ref HEAD)"
source_rev="$(git rev-parse --short HEAD)"
# The site is built from the files on disk. Say so if they differ from the commit.
if [ -n "$(git status --porcelain -- . ../jupyter-notebook/sheet_dynamics.ipynb ../paper/sheet-dynamics.pdf)" ]; then
  source_rev="$source_rev with uncommitted changes"
fi

# --- The site as a git tree, through a temporary index. -----------------------------------
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
echo "→ Recording the site"
tree="$(
  cd "$out"
  export GIT_DIR="$git_dir" GIT_WORK_TREE="$out" GIT_INDEX_FILE="$tmp/index"
  git add -A -f .          # -f: a global ignore file must not drop anything from the site
  git write-tree
)"

# --- Which commit does the new one follow? ------------------------------------------------
local_tip="$(git rev-parse -q --verify "refs/heads/$BRANCH" || true)"
remote_tip=""
if [ -n "$remote" ]; then
  # Learn what the remote holds. A remote without the branch is fine: this is its first deploy.
  git fetch --quiet "$remote" "+refs/heads/$BRANCH:refs/remotes/$remote/$BRANCH" 2>/dev/null || true
  remote_tip="$(git rev-parse -q --verify "refs/remotes/$remote/$BRANCH" || true)"
elif [ -z "$local_tip" ]; then
  # No local branch yet, but a clone may have fetched one: continue it, do not start over.
  remote_tip="$(git for-each-ref --count=1 --format='%(objectname)' "refs/remotes/*/$BRANCH")"
fi

parent="$local_tip"
if [ -n "$remote_tip" ]; then
  if [ -z "$local_tip" ] || git merge-base --is-ancestor "$local_tip" "$remote_tip"; then
    parent="$remote_tip"                       # the remote is level or ahead: continue from it
  elif ! git merge-base --is-ancestor "$remote_tip" "$local_tip"; then
    echo "deploy.sh: the local $BRANCH and $remote/$BRANCH have diverged: each has a commit the" >&2
    echo "           other lacks. To continue from the remote: git branch -f $BRANCH $remote/$BRANCH" >&2
    exit 1
  fi
fi

# --- Commit. ------------------------------------------------------------------------------
if [ -n "$parent" ] && [ "$(git rev-parse "$parent^{tree}")" = "$tree" ]; then
  echo "Nothing changed: $BRANCH already holds this site."
  new_tip="$parent"
else
  # commit-tree does not read commit.gpgsign: sign here when the repository signs its commits.
  sign=""
  if [ "$(git config --type=bool --get commit.gpgsign || true)" = "true" ]; then sign="-S"; fi
  new_tip="$(git commit-tree $sign "$tree" ${parent:+-p "$parent"} -m "$MESSAGE")"
  echo "→ Committed $(git rev-parse --short "$new_tip") to $BRANCH"
fi
if [ "$new_tip" != "$local_tip" ]; then
  # The third argument makes the update fail if the branch moved meanwhile ("" = must not exist).
  git update-ref -m "deploy.sh: site built from $source_branch $source_rev" "refs/heads/$BRANCH" "$new_tip" "$local_tip"
fi

# --- Push, only when a remote was named. --------------------------------------------------
if [ -n "$remote" ]; then
  echo "→ Pushing $BRANCH to $remote"
  git push "$remote" "refs/heads/$BRANCH:refs/heads/$BRANCH"
  echo "Done. If $remote is GitHub, Pages updates in about a minute."
else
  echo "Not pushed. To publish:  git push <remote> $BRANCH    (or: ./deploy.sh <remote>)"
fi
