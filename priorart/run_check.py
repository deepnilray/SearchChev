"""Stand-alone prior-art checker ("is this star really new?").

usage:  python priorart/run_check.py [--only NAME ...] [--force] [--list-pending] [--write-ids FILE] [--sources-md]

For every priorart/in_<name>.csv (BEFORE file, never modified) it writes
  priorart/out_<name>.csv            AFTER file: input columns, verdict, summary columns, one column group per source
                                     (<source>__hit / __name / __period_d / __sep_arcsec)
  priorart/out_<name>_evidence.jsonl raw answer of every source for every star
  priorart/out_<name>.meta.json      sha256 of the input, timestamp, counts, failed sources
and regenerates priorart/SOURCES.md. Inputs whose out_ file already matches their sha256 are skipped unless --force
(or the first line of priorart/RUN is 'force').
Input columns: source_id (Gaia DR3), ra, dec, period_d (our period, days); optional dr4_source_id (DR4 id used as given
for the DR4 sources) and has_dr3 (False: no DR3 counterpart, DR3 tables are not queried and SCoPe matches by position
only); any other columns are carried through."""
import argparse
import datetime
import glob
import hashlib
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verdict as V  # noqa: E402
import sources as S  # noqa: E402

REQUIRED = ["source_id", "ra", "dec", "period_d"]


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def read_input(path):
    d = pd.read_csv(path, dtype={"source_id": "int64"})
    miss = [c for c in REQUIRED if c not in d.columns]
    if miss:
        raise SystemExit(f"{path}: missing columns {miss}")
    if d.source_id.duplicated().any():
        raise SystemExit(f"{path}: duplicate source_id")
    if not (d.period_d > 0).all():
        raise SystemExit(f"{path}: period_d must be positive")
    return d


def inputs():
    return sorted(glob.glob(os.path.join(HERE, "in_*.csv")))


def name_of(path):
    return os.path.basename(path)[3:-4]


def meta_path(name):
    return os.path.join(HERE, f"out_{name}.meta.json")


def pending(force=False):
    run = os.path.join(HERE, "RUN")
    if os.path.exists(run) and open(run).read().strip().splitlines()[:1] == ["force"]:
        force = True
    out = []
    for p in inputs():
        n = name_of(p)
        mp = meta_path(n)
        if force or not os.path.exists(mp) or not any(os.path.exists(os.path.join(HERE, f"out_{n}.csv{x}")) for x in ("", ".age")) \
                or json.load(open(mp)).get("input_sha256") != sha256(p):
            out.append(n)
    return out


def cell(hits, f):
    return ";".join("" if f(h) is None else str(f(h)) for h in hits)


def build_output(D, reg, results):
    """D: input frame; results: {source_key: {source_id: result}} -> output frame (pure, tested)."""
    rows = []
    for r in D.to_dict("records"):
        sid = int(r["source_id"])
        per = {k: results[k][sid] for k in results}
        v = V.verdict(float(r["period_d"]), per)
        row = dict(r)
        row.update(verdict=v["verdict"], matched_sources="; ".join(v["matched"]), other_period_sources="; ".join(v["other"]),
                   flag_only_entries="; ".join(v["flags"]), failed_sources=";".join(v["errors"]),
                   variability_flag_entries="; ".join(v["variability_flags"]), vsx_within_5as=v["vsx_known"])
        for k in results:
            res = per[k]
            hs = res["hits"]
            row[f"{k}__hit"] = "ERROR" if res["status"] != "OK" else ("1" if hs else "0")
            row[f"{k}__name"] = (res["error"] if res["status"] != "OK" else cell(hs, lambda h: h["name"]))
            row[f"{k}__period_d"] = cell(hs, lambda h: ",".join(f"{p:.8g}" for p in h["periods"]) or None)
            row[f"{k}__sep_arcsec"] = cell(hs, lambda h: h["sep"])
        rows.append(row)
    return pd.DataFrame(rows)


def run_one(name, reg, workers):
    path = os.path.join(HERE, f"in_{name}.csv")
    h0 = sha256(path)
    D = read_input(path)
    stars = [dict(source_id=int(r.source_id), ra=float(r.ra), dec=float(r.dec), period_d=float(r.period_d),
                  **({"dr4_source_id": int(r.dr4_source_id)} if "dr4_source_id" in D.columns else {}),
                  **({"has_dr3": str(r.has_dr3).strip().lower() in ("true", "1")} if "has_dr3" in D.columns else {}))
             for r in D.itertuples()]
    print(f"[{name}] {len(stars)} stars, {len(reg)} sources", flush=True)

    def go(src):
        t = datetime.datetime.now()
        try:
            res = src.fn(stars)
        except Exception as e:                       # a source must never take the whole run down
            res = S.all_error(stars, f"{type(e).__name__}: {e}")
        for s in stars:
            res.setdefault(s["source_id"], S.R(error="source returned nothing for this star"))
        bad = sum(1 for s in stars if res[s["source_id"]]["status"] != "OK")
        print(f"  {src.key:32s} {(datetime.datetime.now() - t).total_seconds():6.0f}s  errors {bad}/{len(stars)}", flush=True)
        return src.key, res
    with ThreadPoolExecutor(workers) as ex:
        results = dict(ex.map(go, reg))
    O = build_output(D, reg, {s.key: results[s.key] for s in reg})
    O.to_csv(os.path.join(HERE, f"out_{name}.csv"), index=False)
    with open(os.path.join(HERE, f"out_{name}_evidence.jsonl"), "w") as f:
        for s in stars:
            for k in results:
                res = results[k][s["source_id"]]
                f.write(json.dumps(dict(source_id=s["source_id"], source=k, status=res["status"], error=res["error"],
                                        hits=res["hits"], raw=res.get("raw")), default=str) + "\n")
    assert sha256(path) == h0, "input file changed during the run"
    failed = {}
    for k in results:
        n = sum(1 for s in stars if results[k][s["source_id"]]["status"] != "OK")
        if n:
            failed[k] = dict(stars=n, error=next(results[k][s["source_id"]]["error"] for s in stars if results[k][s["source_id"]]["status"] != "OK"))
    json.dump(dict(input_sha256=h0, finished_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), n_stars=len(stars),
                   verdicts=O.verdict.value_counts().to_dict(), failed_sources=failed), open(meta_path(name), "w"), indent=1)
    print(O[["source_id", "period_d", "verdict", "matched_sources", "failed_sources"]].to_string(), flush=True)
    return O


def sources_md(reg):
    L = ["# Prior-art sources", "",
         "Generated by `priorart/run_check.py --sources-md`. Match rule: a published period within 2% of ours at x1, x0.5 or x2 "
         "gives KNOWN_PERIOD; any other published period (or one whose unit cannot be read) gives KNOWN_OTHER_PERIOD; flag-only "
         "entries (variable flags, classes, lists without periods) are listed; a flag-only entry in VSX, SIMBAD, ALeRCE or SNAD "
         "gives NEW_FLAG_ONLY (not counted as new); any VSX entry within 5 arcsec sets vsx_within_5as (known for VSX submissions); "
         "a source that fails after retries makes the star UNVERIFIED unless a period was already found.", "",
         "| Source key | What | Endpoint / VizieR id | Radius |", "|---|---|---|---|"]
    for s in reg:
        L.append(f"| `{s.key}` | {s.desc} | {s.url} | {s.radius} |")
    L += ["", "VizieR cones query https://vizier.cfa.harvard.edu and https://vizier.idia.ac.za (a hit on either counts; an error only if neither "
          "answers). Period units are read from the VizieR header line; an unknown unit is never guessed (KNOWN_OTHER_PERIOD).", "",
          "## Not checked", "",
          "- Ofek et al. 2020 (ZTF DR1 candidate list): not in VizieR, catsHTM format; not checked here (ZVAR and SCoPe cover the same ZTF data).",
          "- OGLE: the full OGLE collections are not served as VizieR tables for this sky; OGLE variables enter only through VSX, SIMBAD and the "
          "all-VizieR keyword screen.",
          "- Gaia DR2 vari_* tables (superseded by DR3 and DR4; the DR2 large-amplitude list of Mowlavi+2021 is read).",
          "- vari_spurious_signals (Gaia DR3): lists scanning-law artefacts, not stellar periods.",
          "- SuperWASP / NSVS / ASAS archives themselves (only their published variable-star lists are read).",
          "- SIMBAD gives no periods here (type and identifier flags only).",
          "- Catalogues whose VizieR title has no variability keyword are not opened (the title screen can miss a list with an unusual title).",
          "- Gaia vari_classifier_feature / vari_gvd_classifier_feature frequencies (Gaia's generic Lomb-Scargle features, present for every "
          "processed source) are used only when they match our period; a non-matching feature frequency is listed but does not make a star KNOWN_OTHER_PERIOD.",
          "- Gaia DR4 vari_summary and vari_classifier_result (too large for the ARI sync limit): not queried; the DR4 flag and class come from "
          "gaia_source (phot_variable_flag, phot_variable_best_class, phot_variable_score). DR4 periods come from ARI TAP, with the DR4 bulk repository "
          "(gaia-dr4.eu-1.cdn77-storage.com) for the biggest tables.",
          "- ALeRCE periods are read only for objects with a periodic top class (p>=0.5); ZVAR periods of any significance count (the significance is shown in the output)."]
    open(os.path.join(HERE, "SOURCES.md"), "w").write("\n".join(L) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--list-pending", action="store_true")
    ap.add_argument("--write-ids")
    ap.add_argument("--sources-md", action="store_true")
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    reg = S.registry()
    todo = a.only if a.only else pending(a.force)
    if a.sources_md:
        sources_md(reg)
        return
    if a.list_pending:
        print(len(todo), " ".join(todo))
        return
    if a.write_ids:
        ids = pd.concat([read_input(os.path.join(HERE, f"in_{n}.csv"))[["source_id", "ra", "dec"]] for n in todo] or
                        [pd.DataFrame(columns=["source_id", "ra", "dec"])]).drop_duplicates("source_id")
        ids.to_csv(a.write_ids, index=False)
        print(len(ids), "ids for", todo)
        return
    sources_md(reg)
    for n in todo:
        run_one(n, reg, a.workers)
    if not todo:
        print("nothing pending")


if __name__ == "__main__":
    main()
