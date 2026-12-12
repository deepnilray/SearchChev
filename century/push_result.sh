#!/usr/bin/env bash
# push_result.sh SRC DESTPATH : copy a file/dir into branch century-results (created if needed), retrying on races. Never force-pushes.
set -u
SRC=$1; DEST=$2; RB=century-results
URL="https://x-access-token:${TOKEN}@github.com/${REPO}.git"
for k in 1 2 3 4 5 6 7 8; do
  rm -rf pubc
  git clone -q --depth 1 --branch $RB "$URL" pubc 2>/dev/null || { mkdir pubc; (cd pubc; git init -q; git checkout -q -b $RB; git remote add origin "$URL"); }
  mkdir -p "pubc/$(dirname "$DEST")"; cp -r "$SRC" "pubc/$DEST"
  (cd pubc; git add -A; git -c user.name=searchchev-bot -c user.email=bot@users.noreply.github.com commit -qm "add $DEST"; git push -q origin HEAD:$RB) && exit 0
  sleep $((5 + 7 * k))
done
exit 1
