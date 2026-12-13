"""Channel 21 preparation, run once per workflow run on a GitHub runner.
  python prep.py OUTDIR [--pilot-files N]
Writes OUTDIR/alerts.csv   : every Gaia Science Alert in DR4 (source_id, name) with its published class (cls) from the
                             Gaia alerts index (gsaweb); cls is empty when the index cannot be read.
       OUTDIR/pilot_files.txt : the pilot sample, the bulk files holding the most supernova alerts (blind to the
                             detector, which is frozen before the pilot) plus an equal number of random files.
       OUTDIR/prep.json    : counts."""
import os, sys, io, json, time, random, argparse, bisect
import numpy as np, pandas as pd, requests
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "dr4bulk"))
import dr4bulk as B
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"

def tap(q):
    for k in range(6):
        try:
            r = requests.post(TAP, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=600)
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception as e:
            print("tap retry", repr(e)[:200], flush=True); time.sleep(20 * (k + 1))
    raise RuntimeError("TAP failed")

def _parse_index(text):
    d = pd.read_csv(io.StringIO(text), skipinitialspace=True, on_bad_lines="skip", dtype=str)
    d.columns = [c.strip().lstrip("#").strip().lower() for c in d.columns]
    d = d.rename(columns={"class": "cls"})[["name", "cls"]]
    d["name"] = d.name.astype(str).str.strip(); d["cls"] = d.cls.fillna("").astype(str).str.strip()
    return d

def alert_classes():
    """Published classes of the Gaia alerts: the gsaweb index, else its Internet Archive copy, else the VizieR table of
    Hodgkin et al. (2021, J/A+A/652/A76), which covers alerts to early 2020."""
    for url in ("https://gsaweb.ast.cam.ac.uk/alerts/alerts.csv",
                "https://web.archive.org/web/2025id_/http://gsaweb.ast.cam.ac.uk/alerts/alerts.csv",
                "https://web.archive.org/web/2024id_/http://gsaweb.ast.cam.ac.uk/alerts/alerts.csv"):
        try:
            r = requests.get(url, timeout=180); r.raise_for_status()
            d = _parse_index(r.text)
            if (d.cls != "").sum() > 100: print("alert classes from", url, len(d), flush=True); return d
        except Exception as e:
            print("alerts index failed", url, repr(e)[:160], flush=True)
    try:
        from astroquery.vizier import Vizier
        V = Vizier(row_limit=-1, columns=["**"])
        for t in V.get_catalogs("J/A+A/652/A76"):
            cols = {c.lower(): c for c in t.colnames}
            nc = next((cols[c] for c in cols if c in ("name", "alert", "gaia")), None)
            cc = next((cols[c] for c in cols if "class" in c), None)
            if nc and cc:
                d = t[[nc, cc]].to_pandas(); d.columns = ["name", "cls"]
                d["name"] = d.name.astype(str).str.strip(); d["cls"] = d.cls.fillna("").astype(str).str.strip()
                print("alert classes from VizieR J/A+A/652/A76", len(d), flush=True); return d
    except Exception as e:
        print("VizieR alerts failed", repr(e)[:200], flush=True)
    return None

def epoch_files():
    return [l.split("\t")[0].strip().lstrip("./") for l in open(os.path.join(os.path.dirname(HERE), "dr4bulk", "epoch_files.txt")) if l.strip()]

def locate(files, sid, firstmin):
    """Index of the bulk file holding sid: binary search on each file's smallest source_id (footers fetched lazily)."""
    lo, hi = 0, len(files) - 1
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid not in firstmin: firstmin[mid] = B.footer("Photometry/EpochPhotometry/" + files[mid])[0][0]
        if firstmin[mid] <= sid: lo = mid
        else: hi = mid - 1
    return lo

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--pilot-files", type=int, default=60)
    ap.add_argument("--max-sn", type=int, default=300); a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    al = tap("SELECT source_id, name FROM gaiadr4.science_alerts")
    cl = alert_classes()
    al = al.dropna(subset=["source_id"]); al["source_id"] = al.source_id.astype("int64")
    al["name"] = al.name.astype(str).str.strip()
    al = al.merge(cl, on="name", how="left") if cl is not None else al.assign(cls="")
    al["cls"] = al.cls.fillna("").astype(str)
    if (al.cls != "").sum() == 0: sys.exit("STOP: no alert classes could be read from the Gaia alerts index; gate G2 and the alert flags would be empty")
    al.to_csv(os.path.join(a.out, "alerts.csv"), index=False)
    files = epoch_files()
    sn = al[al.cls.str.contains("SN", na=False)].source_id.astype("int64").unique()
    random.Random(21).shuffle(sn := list(sn))
    firstmin, count = {}, {}
    for s in sn[: a.max_sn]:
        try: i = locate(files, int(s), firstmin)
        except Exception as e: print("locate failed", s, repr(e)[:120], flush=True); continue
        count[i] = count.get(i, 0) + 1
    top = [i for i, _ in sorted(count.items(), key=lambda x: -x[1])][: a.pilot_files]
    rest = [i for i in range(len(files)) if i not in set(top)]
    rnd = random.Random(2121).sample(rest, min(a.pilot_files, len(rest)))
    with open(os.path.join(a.out, "pilot_files.txt"), "w") as f:
        for i in top: f.write(f"sn\t{files[i]}\n")
        for i in rnd: f.write(f"random\t{files[i]}\n")
    json.dump(dict(n_alerts=int(len(al)), n_alert_classes=int((al.cls != "").sum()), n_sn_alerts=int(len(sn)),
                   sn_located=int(sum(count.values())), pilot_sn_files=len(top), pilot_random_files=len(rnd),
                   sn_in_pilot_files=int(sum(count[i] for i in top))), open(os.path.join(a.out, "prep.json"), "w"), indent=1)
    print(open(os.path.join(a.out, "prep.json")).read())

if __name__ == "__main__": main()
