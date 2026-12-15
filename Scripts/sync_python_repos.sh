#!/usr/bin/env bash
# Publish the current state of python/toolsrtm and python/scopeinpython to
# their own standalone GitHub repos (ToolsRTMinPython, scopeinpython).
#
# Run this from anywhere, any time you want the split repos to reflect
# RTM-Suite's current state -- there is NO automatic sync, this script IS
# the sync step.
#
# What it does, per package: clones the package's GitHub repo, replaces its
# contents with the package folder from RTM-Suite (skipping build
# artifacts), shows the changed files, asks for a commit message
# (Enter = "update") and pushes it on top of the existing history (plain
# `git push`, never a force-push). If nothing changed, no commit is made.
# Always edit inside RTM-Suite (python/toolsrtm, python/scopeinpython) and
# re-run this script to publish -- edits made directly on GitHub are
# overwritten by the next sync (as a normal, visible commit).
#
# Usage:
#   Scripts/sync_python_repos.sh                  # sync both packages
#   Scripts/sync_python_repos.sh toolsrtm         # just one
#   Scripts/sync_python_repos.sh scopeinpython
#
# Requires: an SSH remote you can push to (git@github.com:CCGCAM/...).

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SCRATCH_DIR="${TMPDIR:-/tmp}/rtm_suite_python_sync"
COMMIT_MSG="update"
BRANCH="main"

declare -A REMOTES=(
  [toolsrtm]="git@github.com:CCGCAM/ToolsRTMinPython.git"
  [scopeinpython]="git@github.com:CCGCAM/scopeinpython.git"
)

sync_one() {
  local pkg="$1"
  local src="$REPO_ROOT/python/$pkg"
  local stage="$SCRATCH_DIR/$pkg-stage"
  local dst="$SCRATCH_DIR/$pkg"
  local remote="${REMOTES[$pkg]}"

  if [ ! -d "$src" ]; then
    echo "ERROR: $src not found -- skipping $pkg" >&2
    return 1
  fi

  echo "== $pkg -> $remote =="

  # 1. Stage a clean copy -- never want local build artifacts in the published repo.
  rm -rf "$stage"
  mkdir -p "$stage"
  cp -r "$src/." "$stage/"
  find "$stage" -type d \( -name ".git" -o -name "__pycache__" -o -name "*.egg-info" -o -name ".pytest_cache" \) -exec rm -rf {} + 2>/dev/null || true
  # Session notes / handoffs are local-only -- never publish them.
  find "$stage" -type d -name "_sessions" -exec rm -rf {} + 2>/dev/null || true
  find "$stage" -type f \( -iname "*SESSION*.md" -o -iname "*HANDOFF*.md" \) -delete
  printf '__pycache__/\n*.egg-info/\n.pytest_cache/\n*.pyc\nbuild/\ndist/\n' > "$stage/.gitignore"

  # 2. Clone the current GitHub repo, keeping its history.
  rm -rf "$dst"
  git clone -q --branch "$BRANCH" "$remote" "$dst"

  # 3. Replace the working tree with the staged package (keep .git), so
  #    files deleted in RTM-Suite are also deleted on GitHub.
  find "$dst" -mindepth 1 -maxdepth 1 ! -name ".git" -exec rm -rf {} +
  cp -r "$stage/." "$dst/"

  # 4. Commit + normal push, only if something changed.
  ( cd "$dst"
    git add -A
    if git diff --cached --quiet; then
      echo "No changes -- nothing to publish."
    else
      git diff --cached --stat
      local msg=""
      if [ -t 0 ]; then
        read -r -p "Commit message for $pkg [$COMMIT_MSG]: " msg
      fi
      git commit -q -m "${msg:-$COMMIT_MSG}"
      git push origin "$BRANCH"
    fi
  )

  rm -rf "$stage"
  echo "== $pkg done =="
  echo
}

if [ "$#" -eq 0 ]; then
  targets=(toolsrtm scopeinpython)
else
  targets=("$@")
fi

for pkg in "${targets[@]}"; do
  if [ -z "${REMOTES[$pkg]+x}" ]; then
    echo "ERROR: unknown package \"$pkg\" -- expected one of: ${!REMOTES[*]}" >&2
    exit 1
  fi
  sync_one "$pkg"
done
