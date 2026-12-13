#!/usr/bin/env bash
# One shard of the real-sky search on a GitHub runner: search one tile at a time, vet, re-check prior art,
# publish after every tile so nothing is lost at the job time limit.
set -u
export CACHE=cache
RB=${RESULTS_BRANCH:-realsky-results}   # realsky-dr4-results when GAIA_RELEASE=dr4
K=$1; N=$2; BUDGET_MIN=${3:-320}
TARGETS=${TARGETS:-ch1}   # ch1b: channel 1b (DR4-processed unflagged stars), published to its own results branch
SFX=""; [ "$TARGETS" = ch1 ] || SFX="_$TARGETS"
OUT=work/shard$K; mkdir -p $OUT cache scratch
cp results/realsky1/model/{frozen.joblib,manifest.json,validation_report.json,val_features.parquet} $OUT/
cp results/realsky1/model/search_state_seed.json $OUT/search_state.json
# DR4 targets: every search tile is searched again from the start (the seed's done list refers to DR3 targets)
[ "${GAIA_RELEASE:-dr3}" = "dr3" ] || python -c "import json;p='$OUT/search_state.json';s=json.load(open(p));s['done']=[];json.dump(s,open(p,'w'))"
# resume: mark every tile already finished by any earlier run as done, so repeated runs continue the sky
URL0="https://x-access-token:${TOKEN}@github.com/${REPO}.git"
if git clone -q --depth 1 --branch "$RB" "${URL_OVERRIDE:-$URL0}" prev 2>/dev/null; then
  python - "$OUT/search_state.json" <<'PY'
import json, glob, sys
p = sys.argv[1]; s = json.load(open(p)); done = set(map(str, s["done"]))
for f in glob.glob("prev/shards/*/*/search_state.json"):
    done |= set(map(str, json.load(open(f))["done"]))
s["done"] = [int(x) if x.isdigit() else x for x in sorted(done)]
json.dump(s, open(p, "w")); print("resume: tiles already done", len(done))
PY
fi
END=$(( $(date +%s) + BUDGET_MIN * 60 ))
# realsky.py keeps 1b's state and hits in *_ch1b files, which are the master copies; the plain names are mirrors
# refreshed after every attempt, for vet, dossier, publish and resume. For ch1 SFX is empty and nothing moves.
[ -z "$SFX" ] || cp $OUT/search_state.json $OUT/search_state$SFX.json
mirror () { [ -z "$SFX" ] && return; cp $OUT/search_state$SFX.json $OUT/search_state.json; [ -f $OUT/search_hits$SFX.csv ] && cp $OUT/search_hits$SFX.csv $OUT/search_hits.csv; }
publish () {
  D=pub/shards/run${GITHUB_RUN_ID:-local}/shard$K
  URL="${URL_OVERRIDE:-https://x-access-token:${TOKEN}@github.com/${REPO}.git}"
  for try in 1 2 3 4 5 6; do
    rm -rf pub; git clone -q --depth 1 --branch "$RB" "$URL" pub 2>/dev/null || { mkdir -p pub && cd pub && git init -q && git checkout -q -b "$RB" && git remote add origin "$URL" && cd ..; }
    mkdir -p $D
    cp $OUT/search_hits.csv $OUT/search_state.json $OUT/dossier.csv $D/ 2>/dev/null
    for v in $OUT/vet_t*; do [ -d "$v" ] && mkdir -p $D/$(basename $v) && cp $v/vetting.csv $v/*.png $v/*_lc.npz $D/$(basename $v)/ 2>/dev/null; done
    python seal.py "$D"   # results are encrypted before publishing (SEAL_RECIPIENT); search_state.json stays readable for resuming
    cd pub; git add -A; git -c user.name=searchchev-bot -c user.email=bot@users.noreply.github.com commit -qm "shard $K run ${GITHUB_RUN_ID:-local}" || { cd ..; return; }
    if git push -q origin HEAD:"$RB"; then cd ..; return; fi
    cd ..; sleep $(( RANDOM % 20 + 5 ))
  done
}
while [ $(date +%s) -lt $(( END - 45 * 60 )) ]; do
  before=$(python -c "import json;print(len(json.load(open('$OUT/search_state.json'))['done']))")
  python realsky.py search --targets $TARGETS --out $OUT --cache cache --scratch scratch --shard $K --nshards $N --max-tiles 1 --hours 5 --workers 4 --extra-orders --short-channel --search-bmax 90; rc=$?
  mirror
  if [ $rc -ne 0 ]; then
    echo "tile failed, retrying (a tile is skipped after two failures)"; rm -f cache/ztf_*.pkl scratch/*.pkl; sleep 30; continue
  fi
  after=$(python -c "import json;print(len(json.load(open('$OUT/search_state.json'))['done']))")
  OUT=$OUT timeout 1200 python vet_pending.py
  OUT=$OUT timeout 1200 python dossier.py
  publish
  [ "$after" -gt "$before" ] || break
  rm -f cache/ztf_*.pkl scratch/*.pkl
done
