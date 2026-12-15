#!/usr/bin/env bash
# Publish ToolsRTM and SCOPEinR from RTM-Suite to their standalone GitLab repos.
#
# Each publish clones the current GitLab repo, replaces its contents with the
# package from RTM-Suite, shows the changed files, asks for a commit message
# (Enter = "update") and pushes it on top of the existing history (plain
# `git push`, never a force-push). If nothing changed, no commit is made. Make package changes in RTM-Suite, not in the standalone
# GitLab repositories.
#
# Usage:
#   Scripts/sync_r_repos.sh              # publish both packages
#   Scripts/sync_r_repos.sh toolsrtm     # publish only ToolsRTM
#   Scripts/sync_r_repos.sh scopeinr     # publish only SCOPEinR
#
# Requires SSH push access to git@gitlab.com:caminoccg/...

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SCRATCH_DIR="${TMPDIR:-/tmp}/rtm_suite_r_sync"
COMMIT_MSG="update"
BRANCH="main"

declare -A SOURCES=(
  [toolsrtm]="ToolsRTM"
  [scopeinr]="SCOPEinR"
)
declare -A REMOTES=(
  [toolsrtm]="git@gitlab.com:caminoccg/toolsrtm.git"
  [scopeinr]="git@gitlab.com:caminoccg/scopeinr.git"
)

sync_one() {
  local pkg="$1"
  local src="$REPO_ROOT/${SOURCES[$pkg]}"
  local stage="$SCRATCH_DIR/$pkg-stage"
  local dst="$SCRATCH_DIR/$pkg"
  local remote="${REMOTES[$pkg]}"

  if [ ! -f "$src/DESCRIPTION" ]; then
    echo "ERROR: R package DESCRIPTION not found at $src" >&2
    return 1
  fi

  echo "== ${SOURCES[$pkg]} -> $remote =="

  # 1. Stage a clean copy of the package (without repo metadata or local
  #    R build/check artifacts).
  rm -rf "$stage"
  mkdir -p "$stage"
  cp -r "$src/." "$stage/"
  find "$stage" -type d \( \
    -name ".git" -o \
    -name ".Rcheck" -o \
    -name "revdep" -o \
    -name "check" \
  \) -exec rm -rf {} + 2>/dev/null || true
  find "$stage" -type f \( \
    -name ".Rhistory" -o \
    -name ".RData" -o \
    -name "*.Rproj.user" -o \
    -name "*.tar.gz" \
  \) -delete
  # Session notes / handoffs are local-only -- never publish them.
  find "$stage" -type d -name "_sessions" -exec rm -rf {} + 2>/dev/null || true
  find "$stage" -type f \( -iname "*SESSION*.md" -o -iname "*HANDOFF*.md" \) -delete

  # 2. Clone the current GitLab repo, keeping its history.
  rm -rf "$dst"
  git clone -q --branch "$BRANCH" "$remote" "$dst"

  # 3. Replace the working tree with the staged package (keep .git), so
  #    files deleted in RTM-Suite are also deleted in GitLab.
  find "$dst" -mindepth 1 -maxdepth 1 ! -name ".git" -exec rm -rf {} +
  cp -r "$stage/." "$dst/"

  # 4. Commit + normal push, only if something changed.
  (
    cd "$dst"
    git add -A
    if git diff --cached --quiet; then
      echo "No changes -- nothing to publish."
    else
      git diff --cached --stat
      local msg=""
      if [ -t 0 ]; then
        read -r -p "Commit message for ${SOURCES[$pkg]} [$COMMIT_MSG]: " msg
      fi
      git commit -q -m "${msg:-$COMMIT_MSG}"
      git push origin "$BRANCH"
    fi
  )

  rm -rf "$stage"
  echo "== ${SOURCES[$pkg]} done =="
  echo
}

if [ "$#" -eq 0 ]; then
  targets=(toolsrtm scopeinr)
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
