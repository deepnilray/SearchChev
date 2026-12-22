#!/usr/bin/env bash
# Check out the results branch at ../results (creating it, empty, on first use).
set -eu
B=spherex-mwd-results
git config user.name "github-actions[bot]"
git config user.email "41898282+github-actions[bot]@users.noreply.github.com"
if ! git ls-remote --exit-code --heads origin "$B" >/dev/null 2>&1; then
  tree=$(git mktree </dev/null)
  commit=$(git commit-tree "$tree" -m "results branch")
  git push origin "$commit:refs/heads/$B" || true   # another job may have created it
fi
git fetch -q origin "$B"
git worktree add -q ../results -B "$B" "origin/$B"
