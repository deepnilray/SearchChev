"""Launch and resume the DASCH, dr4bulk and X-ray searches, but only once the Gaia DR4 real-sky search has finished.

    python ops/advance.py            # look, decide, commit and push (needs gh and push access to dr4-engine)
    python ops/advance.py --dry-run  # look and print what it would do, change nothing

Safe to run on a schedule (every 6 h). It never cancels or edits a running workflow, and it does nothing at all while
a realsky run is queued or in progress or fewer than 5233 tiles are done on realsky-dr4-results.
  dr4bulk: first call sets PHASE=search and max-parallel 3; later calls bump `serial` when no dr4bulk run is active and files remain.
  dasch:   first call sets mode "full"; later calls bump `generation` when no dasch run is active, pixels remain and the
           previous generation added pixels (a generation that adds none is reported as stalled, not repeated).
  xray:    first call creates xray/RUN; once that run has succeeded, a later call creates xray/FINAL.
Runner use after launch: dr4bulk 3 + dasch 2 + xray 2 at most, against the 20-runner account limit."""
import json, os, re, subprocess, sys, tempfile

REPO = "deepnilray/SearchChev"
URL = f"https://github.com/{REPO}.git"
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
REALSKY_TILES = 5233
TEST = "--test-skip-realsky" in sys.argv   # for checking the logic only: skips the realsky gate, implies --dry-run
DRY = "--dry-run" in sys.argv or TEST


def sh(*a, cwd=None, check=True):
    r = subprocess.run(a, cwd=cwd, capture_output=True, text=True)
    if check and r.returncode: raise RuntimeError(f"{a}: {r.stderr[-800:]}")
    return r.stdout


def runs(workflow, n=1):
    return json.loads(sh("gh", "run", "list", "-R", REPO, "-w", workflow, "-L", str(n), "--json", "databaseId,status,conclusion,createdAt"))


def active(workflow):
    return any(r["status"] != "completed" for r in runs(workflow, 5))


def branch_tree(branch):
    """(temp dir, list of paths) of a results branch, without downloading file contents."""
    d = tempfile.mkdtemp(prefix="adv_")
    sh("git", "init", "-q", d)
    sh("git", "fetch", "-q", "--depth", "1", "--filter=blob:none", URL, branch, cwd=d)
    return d, sh("git", "ls-tree", "-r", "--name-only", "FETCH_HEAD", cwd=d).split()


def realsky_tiles():
    d, paths = branch_tree("realsky-dr4-results")
    done = set()
    for p in paths:
        if p.endswith("search_state.json"):
            done |= {str(x) for x in json.loads(sh("git", "show", "FETCH_HEAD:" + p, cwd=d)).get("done", [])}
    return len(done)


def dr4bulk_remaining():
    total = sum(1 for _ in open(os.path.join(ROOT, "dr4bulk", "south_files.txt")))
    _, paths = branch_tree("dr4bulk-results")
    done = {p.split("/")[1] for p in paths if p.startswith(("results/", "failed/")) and p.count("/") >= 2}
    return total - len(done), total


def dasch_done():
    _, paths = branch_tree("dasch-results")
    return {p.split("/")[-2] for p in paths if p.startswith("full/pixels/") and p.endswith("/field_summary.json")}


def busy_jobs():
    """(running, queued) jobs over all active SearchChev runs. Jobs in Deepnil's other repos are not visible here,
    so a queued job is taken as the sign that the 20-runner account limit is reached."""
    run_n = que_n = 0
    for st in ("in_progress", "queued"):
        ids = sh("gh", "api", f"repos/{REPO}/actions/runs?status={st}&per_page=100", "-q", ".workflow_runs[].id").split()
        for i in ids:
            js = sh("gh", "api", f"repos/{REPO}/actions/runs/{i}/jobs?per_page=100", "-q", ".jobs[].status").split()
            run_n += js.count("in_progress"); que_n += js.count("queued")
    return run_n, que_n


MAX_NEW = 7      # dr4bulk 3 + dasch 2 + xray 2
KEEP_FREE = 2    # brief: keep 2 of the 20 runners free


def main():
    st = runs("realsky.yml", 1)
    rs_status = st[0]["status"] if st else "none"
    if TEST:
        print(f"TEST: realsky gate skipped (realsky {rs_status}, {realsky_tiles()}/{REALSKY_TILES} tiles)")
    elif rs_status != "completed":
        print(f"realsky run {st[0]['databaseId']} is {rs_status}: nothing launched"); return
    tiles = REALSKY_TILES if TEST else realsky_tiles()
    if tiles < REALSKY_TILES:
        print(f"realsky has {tiles}/{REALSKY_TILES} tiles and no run active: nothing launched (it should restart itself)"); return
    print(f"realsky finished ({tiles}/{REALSKY_TILES} tiles)")
    run_n, que_n = busy_jobs()
    if que_n or run_n + MAX_NEW > 20 - KEEP_FREE:
        print(f"runners busy ({run_n} running, {que_n} queued in SearchChev): nothing launched, run again later"); return

    wd = tempfile.mkdtemp(prefix="adv_eng_")
    sh("git", "clone", "-q", "--depth", "20", "-b", "dr4-engine", URL, wd)
    changed, notes = [], []

    # --- dr4bulk (dr4bulk/HOLD, while present, stops every dr4bulk launch; see that file for the reason)
    trig = os.path.join(wd, "dr4bulk", "TRIGGER"); t = open(trig).read()
    hold = os.path.join(wd, "dr4bulk", "HOLD")
    phase = re.search(r"^PHASE=(\w+)", t, re.M).group(1); serial = int(re.search(r"^serial=(\d+)", t, re.M).group(1))
    left, total = dr4bulk_remaining()
    if os.path.exists(hold):
        notes.append("dr4bulk: HELD (" + open(hold).read().strip().splitlines()[0] + ")")
    elif phase != "search":
        open(trig, "w").write(f"PHASE=search\nserial={serial + 1}\n")
        yml = os.path.join(wd, ".github", "workflows", "dr4bulk.yml"); y = open(yml).read()
        y2 = re.sub(r"max-parallel: 2( +#[^\n]*)?", "max-parallel: 3           # full search after realsky ended", y, count=1)
        open(yml, "w").write(y2)
        changed += [trig, yml]; notes.append(f"dr4bulk: search phase launched (3 runners), {total} files")
    elif active("dr4bulk.yml"):
        notes.append(f"dr4bulk: run active, {left}/{total} files left")
    elif left > 0:
        open(trig, "w").write(f"PHASE=search\nserial={serial + 1}\n"); changed.append(trig)
        notes.append(f"dr4bulk: resumed, {left}/{total} files left")
    else:
        notes.append("dr4bulk: all files done")

    # --- dasch
    rj = os.path.join(wd, "dasch", "trigger", "run.json"); cfg = json.load(open(rj))
    norder = sum(1 for _ in open(os.path.join(wd, "dasch", "order.txt")))
    ndone = len(dasch_done())
    if cfg.get("mode") != "full":
        cfg.update(mode="full", generation=int(cfg.get("generation", 0)) + 1, done_at_launch=ndone,
                   note="full run, 2 runners; resumed by ops/advance.py")
        json.dump(cfg, open(rj, "w")); changed.append(rj); notes.append(f"dasch: full run launched, {norder} pixels")
    elif active("dasch.yml"):
        notes.append(f"dasch: run active, {ndone}/{norder} pixels done")
    elif ndone >= norder:
        notes.append("dasch: all pixels done")
    elif ndone <= int(cfg.get("done_at_launch", -1)):
        notes.append(f"dasch: STALLED, generation {cfg['generation']} added no pixels ({ndone}/{norder}); not resumed")
    else:
        cfg.update(generation=int(cfg["generation"]) + 1, done_at_launch=ndone)
        json.dump(cfg, open(rj, "w")); changed.append(rj); notes.append(f"dasch: resumed, {ndone}/{norder} pixels done")

    # --- xray
    run_f, fin_f = os.path.join(wd, "xray", "RUN"), os.path.join(wd, "xray", "FINAL")
    if not os.path.exists(run_f):
        open(run_f, "w").write("launched by ops/advance.py after the realsky search finished\n"); changed.append(run_f)
        notes.append("xray: full run launched (2 runners)")
    elif active("xray-run.yml") or active("xray-final.yml"):
        notes.append("xray: run active")
    elif not os.path.exists(fin_f):
        last = runs("xray-run.yml", 1)
        if last and last[0]["conclusion"] == "success":
            open(fin_f, "w").write(f"after xray-run {last[0]['databaseId']}\n"); changed.append(fin_f)
            notes.append("xray: final prior-art check launched")
        else:
            notes.append(f"xray: last xray-run {last[0]['databaseId'] if last else '-'} did not succeed; not re-run")
    else:
        notes.append("xray: run and final check done")

    print("\n".join(notes))
    if not changed: print("nothing to push"); return
    if DRY:
        print("dry run: would commit", [os.path.relpath(c, wd) for c in changed]); return
    sh("gh", "auth", "setup-git", check=False)
    sh("git", "add", "--", *changed, cwd=wd)
    sh("git", "-c", "user.name=searchchev-bot", "-c", "user.email=bot@users.noreply.github.com", "commit", "-qm",
       "ops/advance.py: " + "; ".join(notes), cwd=wd)
    sh("git", "pull", "-q", "--rebase", "origin", "dr4-engine", cwd=wd)
    sh("git", "push", "-q", "origin", "HEAD:dr4-engine", cwd=wd)
    print("pushed")


if __name__ == "__main__":
    main()
