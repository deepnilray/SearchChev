"""Workflow worker. Usage: python worker.py SHARD NSHARDS BUDGET_MIN
Reads dasch/trigger/run.json: {"mode": "test"|"full", "test_pixels": [...], "holdout_pixels": [...]}.
Results are pushed to branch dasch-results after every pixel (env TOKEN, REPO): test mode under pixels/<pix>, full mode
under full/pixels/<pix> (so test pixels scored with earlier rules are never mistaken for finished full-run pixels)."""
import os, sys, json, time, shutil, subprocess, glob, hashlib, re
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import run_shard

RB = "dasch-results"


def sh(*a, cwd=None, check=False):
    return subprocess.run(a, cwd=cwd, capture_output=True, text=True, check=check)


def clone_results(dst):
    """Blob-less, checkout-less clone of the results branch: the index holds the branch tree, no files on disk, so the
    clone stays small however many pixels the branch holds."""
    shutil.rmtree(dst, ignore_errors=True)
    url = f"https://x-access-token:{os.environ['TOKEN']}@github.com/{os.environ['REPO']}.git"
    r = sh("git", "clone", "-q", "--depth", "1", "--no-checkout", "--filter=blob:none", "--single-branch", "--branch", RB, url, dst)
    if r.returncode != 0:
        os.makedirs(dst); sh("git", "init", "-q", cwd=dst); sh("git", "checkout", "-q", "-b", RB, cwd=dst)
        sh("git", "remote", "add", "origin", url, cwd=dst)
    else:
        sh("git", "read-tree", "HEAD", cwd=dst, check=True)
    return dst


def subdir(mode):
    return "pixels" if mode == "test" else os.path.join("full", "pixels")


def done_pixels(d, mode):
    """pixels whose field_summary.json is on the results branch (read from the tree, not the disk)."""
    out = sh("git", "ls-tree", "-r", "--name-only", "HEAD", subdir(mode) + "/", cwd=d).stdout.split()
    return {int(x.split("/")[-2]) for x in out if x.endswith("/field_summary.json")}


def publish(pix, outdir, tag, mode):
    for k in range(8):
        d = clone_results("pub")
        rel = os.path.join(subdir(mode), str(pix)); dst = os.path.join(d, rel)
        sh("git", "rm", "-r", "-q", "--cached", "--ignore-unmatch", "--", rel, cwd=d)   # replace an earlier copy of this pixel
        shutil.rmtree(dst, ignore_errors=True)
        shutil.copytree(outdir, dst, ignore=shutil.ignore_patterns("clean_lcs.pkl.gz"))
        sh("git", "add", "--", rel, cwd=d)          # never -A: nothing else is on disk, -A would stage the deletion of every other file
        r = sh("git", "-c", "user.name=searchchev-bot", "-c", "user.email=bot@users.noreply.github.com", "commit", "-qm",
               f"pixel {pix} ({tag})", cwd=d)
        if sh("git", "push", "-q", "origin", f"HEAD:{RB}", cwd=d).returncode == 0: return True
        time.sleep(5 + 7 * k)
    return False


def seal_outputs(out):
    """Encrypt the candidate-bearing files (../seal.py, age) before they are committed; the JSON summaries and the
    comparator calibration table stay readable.  clean_lcs.pkl.gz is never published (test-mode artifact only)."""
    sys.path.insert(0, os.path.dirname(here)); import seal, tarfile
    lcdir = os.path.join(out, "lc")   # lc/<source_id>.csv -> one lc.tar, so sealed file names do not list candidate ids
    if os.path.isdir(lcdir):
        with tarfile.open(os.path.join(out, "lc.tar"), "w") as t: t.add(lcdir, arcname="lc")
        shutil.rmtree(lcdir)
    keep = {"calibration_table.csv", "clean_lcs.pkl.gz"}
    files = [os.path.join(b, f) for b, _, fs in os.walk(out) for f in fs if not f.endswith((".json", ".age")) and f not in keep]
    seal.seal_files(files)


CODE_FILES = ("analysis.py", "run_shard.py", "catalogs.py", "dasch_api.py", "dasch_series.py")


def code_sha():
    """sha256 (first 16 hex) of the code that decides what a candidate is; FROZEN.md must list it before a full run."""
    h = hashlib.sha256()
    for f in CODE_FILES: h.update(open(os.path.join(here, f), "rb").read())
    return h.hexdigest()[:16]


def frozen_shas():
    txt = open(os.path.join(here, "FROZEN.md")).read()
    return set(re.findall(r"(?:frozen|deviation)_code_sha:\s*([0-9a-f]{16})", txt))


def main():
    shard, nsh, budget = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    t_end = time.time() + budget * 60
    cfg = json.load(open(os.path.join(here, "trigger", "run.json")))
    mode = cfg.get("mode", "full")
    if mode != "test" and code_sha() not in frozen_shas():
        sys.exit(f"code sha {code_sha()} is not listed in dasch/FROZEN.md (frozen_code_sha / deviation_code_sha): refusing a full run")
    prev = clone_results("prev"); done = done_pixels(prev, mode)
    if mode == "test":
        todo = (list(cfg["test_pixels"]) + list(cfg.get("holdout_pixels", [])))[shard::nsh]
    else:
        order = [int(x) for x in open(os.path.join(here, "order.txt"))]
        rem = [p for p in order if p not in done]
        todo = rem[shard::nsh]
        if cfg.get("max_pixels"): todo = todo[:cfg["max_pixels"]]
    print(f"shard {shard}: mode {mode}, {len(todo)} pixels to do, {len(done)} already done", flush=True)
    est = 0.8
    for pix in todo:
        if time.time() > t_end - 20 * 60: print("budget nearly used; stopping"); break
        # a pixel finished by the other shard's earlier run? (cheap re-check every pixel)
        out = os.path.join("work", str(pix)); shutil.rmtree(out, ignore_errors=True)
        t0 = time.time()
        try:
            info = run_shard.run(pix, out, cache_lc=(mode == "test"), deadline=t_end - 15 * 60, est_s_per_star=est)
        except Exception as e:
            print("pixel", pix, "failed:", repr(e), flush=True); continue
        if info is None: print("pixel", pix, "deferred (not enough time)", flush=True); continue
        if info["n_lc_fetched"] > 20: est = max(0.3, 1.3 * info["seconds_lc"] / info["n_lc_fetched"])
        info["wall_s"] = time.time() - t0
        json.dump(info, open(os.path.join(out, "field_summary.json"), "w"), indent=1, default=str)
        seal_outputs(out)
        ok = publish(pix, out, f"run {os.environ.get('GITHUB_RUN_ID', 'local')} shard {shard}", mode)
        print(f"pixel {pix}: {info['n_lc_fetched']} LCs, {info['stars_per_hour']:.0f} stars/h, "
              f"{info.get('n_candidates_raw')} raw candidates, published={ok}, {info['wall_s']/60:.1f} min", flush=True)
        if mode == "test":
            os.makedirs("artifacts", exist_ok=True); shutil.copy(os.path.join(out, "clean_lcs.pkl.gz"), f"artifacts/{pix}.pkl.gz")


main()
