"""One shard of the DR4 bulk survey on a GitHub runner.  Resumable: finished files are the directories already present on branch
dr4bulk-results.  Results of a file are committed together, in batches, so a stopped job loses at most one batch.
  python runner.py --phase validation|search --shard K --nshards N --budget-min M [--limit n]
Layout on the results branch:  <phase>/<file id>/{candidates_raw.csv, events_raw.csv, events_lc.npz, lc_<source_id>.npz, allstats.csv.gz (validation)}
                                every file but *.json is sealed (../seal.py, age) before it is committed; validation files also
                                carry vsx_matches.csv.gz (allstats rows of known VSX variables only, readable) and vsx_summary.json
                                progress/<phase>_<run>_<shard>.jsonl   (one done.json per file)    failed/<file id>.json"""
import os, sys, re, json, time, shutil, subprocess, argparse, hashlib, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
BR = os.environ.get("DR4BULK_BRANCH", "dr4bulk-results")
VAL_N = 150                      # validation sample: first 150 of the 1533 files tagged 'validation' (sealed by sha1 of the file name)

def fid(fn):                     # data/region=A10222/sector_001/EpochPhotometry_A10222_001_005.parquet -> A10222_001_005
    return re.search(r"EpochPhotometry_(.+)\.parquet", fn).group(1)

def code_sha():
    return hashlib.sha256(b"".join(open(os.path.join(HERE, x), "rb").read() for x in ("dr4bulk.py", "events.py"))).hexdigest()[:16]

def file_list(phase):
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "south_files.txt"))]
    val = [r for r in rows if r[0] == "validation"]; srch = [r for r in rows if r[0] == "search"]
    if phase == "validation": return val[:VAL_N]
    return srch + val            # the sealed files are searched last, with the frozen code

def sh(cmd, cwd=None, check=True):
    r = subprocess.run(cmd, cwd=cwd, shell=isinstance(cmd, str), capture_output=True, text=True)
    if check and r.returncode: raise RuntimeError(f"{cmd}\n{r.stdout}\n{r.stderr}"[-1500:])
    return r

def clone(url, dest):
    shutil.rmtree(dest, ignore_errors=True)
    sh(["git", "clone", "-q", "--depth", "1", "--no-checkout", "--filter=blob:none", "--single-branch", "-b", BR, url, dest])
    sh(["git", "read-tree", "HEAD"], cwd=dest)             # index = branch tree, no files on disk

def listing(url, tmp, sub, marker=None):
    """File ids under sub/ on the results branch; with marker, only those whose directory holds that file."""
    clone(url, tmp)
    if marker is None:
        out = sh(["git", "ls-tree", "--name-only", "HEAD", sub + "/"], cwd=tmp).stdout.split()
        return {os.path.basename(x) for x in out}
    out = sh(["git", "ls-tree", "-r", "--name-only", "HEAD", sub + "/"], cwd=tmp).stdout.split()
    return {x.split("/")[-2] for x in out if x.count("/") >= 2 and x.split("/")[-1] == marker}

VSX = {}
def vsx_table():
    """VSX periodic variables south of dec -30 (vsx_fetch.py), downloaded once per job."""
    if "V" not in VSX:
        import pandas as pd
        p = os.path.join("work", "vsx_south.csv")
        if not os.path.exists(p):
            os.makedirs("work", exist_ok=True); sh([sys.executable, os.path.join(HERE, "vsx_fetch.py"), p])
        VSX["V"] = pd.read_csv(p)
    return VSX["V"]

def finish_outputs(out, phase):
    """Validation: write the VSX matches (known stars only) while allstats is readable.  Then seal every file but *.json."""
    if phase == "validation":
        import pandas as pd, vsxmatch
        p = os.path.join(out, "allstats.csv.gz"); V = vsx_table()
        A = pd.read_csv(p) if os.path.exists(p) else pd.DataFrame(columns=["source_id", "ra", "dec"])
        vsxmatch.match(A, V).to_csv(os.path.join(out, "vsx_matches.csv.gz"), index=False)
        json.dump({"sources": len(A), "vsx_entries": len(V)}, open(os.path.join(out, "vsx_summary.json"), "w"))
    pack_lcs(out)
    sys.path.insert(0, os.path.dirname(HERE)); import seal
    keep = {"vsx_matches.csv.gz"}
    seal.seal_files([os.path.join(out, f) for f in os.listdir(out) if not f.endswith(".json") and f not in keep])

def pack_lcs(out):
    """lc_<source_id>.npz files go into one lc_candidates.tar, so the sealed file names do not list candidate ids."""
    import tarfile
    fs = sorted(f for f in os.listdir(out) if f.startswith("lc_") and f.endswith(".npz"))
    if not fs: return
    with tarfile.open(os.path.join(out, "lc_candidates.tar"), "w") as t:
        for f in fs: t.add(os.path.join(out, f), arcname=f)
    for f in fs: os.remove(os.path.join(out, f))

def publish(url, tmp, items, tag):
    """items: list of (phase_dir, file id, local dir).  Fresh clone, add, commit, push; retried on a push race."""
    for k in range(8):
        clone(url, tmp)
        for ph, i, loc in items:
            dst = os.path.join(tmp, ph, i); shutil.rmtree(dst, ignore_errors=True); shutil.copytree(loc, dst)
        os.makedirs(os.path.join(tmp, "progress"), exist_ok=True)
        pj = os.path.join(tmp, "progress", tag + ".jsonl")
        with open(pj, "w") as f:
            for line in ITEMS_LOG: f.write(line + "\n")
        paths = [os.path.join(ph, i) for ph, i, _ in items] + [os.path.join("progress", tag + ".jsonl")]
        sh(["git", "add", "--"] + paths, cwd=tmp)      # never -A: the checkout is empty, -A would stage the deletion of every other file
        sh(["git", "-c", "user.name=searchchev-bot", "-c", "user.email=bot@users.noreply.github.com", "commit", "-qm", f"{tag}: +{len(items)} files"], cwd=tmp)
        r = sh(["git", "push", "-q", "origin", "HEAD:" + BR], cwd=tmp, check=False)
        if r.returncode == 0: return True
        print("push retry", r.stderr[-200:], flush=True); time.sleep(random.uniform(5, 25))
    return False

ITEMS_LOG = []

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--phase", required=True); ap.add_argument("--shard", type=int, required=True)
    ap.add_argument("--nshards", type=int, required=True); ap.add_argument("--budget-min", type=float, default=330); ap.add_argument("--limit", type=int, default=10 ** 9)
    ap.add_argument("--batch", type=int, default=8); a = ap.parse_args()
    t_start = time.time()
    if a.phase == "search":
        fz = open(os.path.join(HERE, "FROZEN.md")).read() if os.path.exists(os.path.join(HERE, "FROZEN.md")) else ""
        if code_sha() not in re.findall(r"(?:frozen|deviation)_code_sha:\s*([0-9a-f]{16})", fz):
            sys.exit(f"REFUSED: code {code_sha()} is not frozen (see FROZEN.md)")
    token = os.environ.get("GH_TOKEN", ""); repo = os.environ.get("GITHUB_REPOSITORY", "deepnilray/SearchChev")
    url = f"https://x-access-token:{token}@github.com/{repo}.git" if token else f"https://github.com/{repo}.git"
    ph_dir = a.phase if a.phase == "validation" else "results"
    done = listing(url, "pubtmp", ph_dir, "vsx_summary.json" if a.phase == "validation" else None)   # a validation file counts as done once it carries its VSX matches
    failed = listing(url, "pubtmp", "failed")
    files = [r for k, r in enumerate(file_list(a.phase)) if k % a.nshards == a.shard]
    todo = [r for r in files if fid(r[1]) not in done and fid(r[1]) not in failed][:a.limit]
    print(f"shard {a.shard}/{a.nshards} phase {a.phase}: {len(files)} files, {len(done)} done in total, {len(todo)} to do; code {code_sha()}", flush=True)
    if a.phase == "validation" and todo: vsx_table()   # fail the job here, not every file, if VSX cannot be downloaded
    run = os.environ.get("GITHUB_RUN_ID", "local"); tag = f"{a.phase}_{run}_{a.shard}"
    batch, nfiles = [], 0
    import dr4bulk
    dr4bulk.PROCESSED = {r[1] for r in file_list(a.phase)}   # boundary stars belong to the first file this phase processes
    for tag_, fn, size, dmin in todo:
        if time.time() - t_start > a.budget_min * 60: print("time budget reached", flush=True); break
        i = fid(fn); out = os.path.join("work", i); shutil.rmtree(out, ignore_errors=True)
        ok = False
        for attempt in (1, 2):
            try:
                dr4bulk.process(fn, out, "validation" if a.phase == "validation" else "search")
                finish_outputs(out, a.phase); ok = True; break
            except Exception as e:
                print("file failed", i, attempt, repr(e)[:300], flush=True); shutil.rmtree(out, ignore_errors=True)
        if not ok:
            d = os.path.join("failed_tmp", i); os.makedirs(d, exist_ok=True); json.dump({"file": fn, "run": run}, open(os.path.join(d, "done.json"), "w"))
            batch.append(("failed", i, d)); continue
        batch.append((ph_dir, i, out)); ITEMS_LOG.append(open(os.path.join(out, "done.json")).read().replace("\n", " ")); nfiles += 1
        if len(batch) >= a.batch:
            flush(url, batch, tag); batch = []
    if batch: flush(url, batch, tag)
    print(f"shard finished: {nfiles} files in {round((time.time() - t_start) / 60, 1)} min", flush=True)

def flush(url, batch, tag):
    for k in range(5):
        if publish(url, "pubtmp", batch, tag): break
        print("PUBLISH FAILED, retrying", flush=True); time.sleep(60)
    else:
        raise SystemExit("PUBLISH FAILED repeatedly; local results kept in work/")
    for _, _, loc in batch: shutil.rmtree(loc, ignore_errors=True)

if __name__ == "__main__": main()
