#!/bin/bash
# usage: publish.sh <subdir on xray-results> <file>...   (files are copied to /tmp/pub first so the branch switch cannot lose them)
sub=$1; shift
git config user.name searchchev-bot; git config user.email bot@users.noreply.github.com
rm -rf /tmp/pub; mkdir -p /tmp/pub; for f in "$@"; do cp "$f" /tmp/pub/ 2>/dev/null || true; done
if git fetch -q origin xray-results 2>/dev/null; then git checkout -q -f -B xray-results origin/xray-results
else git checkout -q --orphan xray-results; git rm -rqf . 2>/dev/null; git clean -qfdx -e out; fi
mkdir -p "$sub"; cp /tmp/pub/* "$sub"/ 2>/dev/null
git add "$sub"; git commit -qm "xray results: $sub" || exit 0
for i in 1 2 3 4 5; do git pull -q --rebase origin xray-results 2>/dev/null; git push -q origin HEAD:xray-results && break; sleep 15; done
