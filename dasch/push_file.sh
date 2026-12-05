#!/usr/bin/env bash
# push_file.sh SRC DESTPATH : copy a file/dir into branch dasch-results (creating it if needed), retrying on races.
set -u
SRC=$1; DEST=$2; RB=dasch-results
URL="https://x-access-token:${TOKEN}@github.com/${REPO}.git"
for k in 1 2 3 4 5 6 7 8; do
  rm -rf pubf
  git clone -q --depth 1 --branch $RB "$URL" pubf 2>/dev/null || { mkdir pubf; (cd pubf; git init -q; git checkout -q -b $RB; git remote add origin "$URL"); }
  mkdir -p "pubf/$(dirname "$DEST")"; cp -r "$SRC" "pubf/$DEST"
  (cd pubf; git add -A; git -c user.name=searchchev-bot -c user.email=bot@users.noreply.github.com commit -qm "add $DEST"; git push -q origin HEAD:$RB) && exit 0
  sleep $((5 + 7 * k))
done
exit 1
