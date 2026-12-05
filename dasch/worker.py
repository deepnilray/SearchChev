"""Workflow worker. Usage: python worker.py SHARD NSHARDS BUDGET_MIN
Reads dasch/trigger/run.json: {"mode": "test"|"full", "test_pixels": [...]}.
Results are pushed to branch dasch-results after every pixel (env TOKEN, REPO)."""
import os, sys, json, time, shutil, subprocess, glob
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import run_shard

RB = "dasch-results"


def sh(*a, cwd=None, check=False):
    return subprocess.run(a, cwd=cwd, capture_output=True, text=True, check=check)


def clone_results(dst):
    shutil.rmtree(dst, ignore_errors=True)
    url = f"https://x-access-token:{os.environ['TOKEN']}@github.com/{os.environ['REPO']}.git"
    r = sh("git", "clone", "-q", "--depth", "1", "--branch", RB, url, dst)
    if r.returncode != 0:
        os.makedirs(dst); sh("git", "init", "-q", cwd=dst); sh("git", "checkout", "-q", "-b", RB, cwd=dst)
        sh("git", "remote", "add", "origin", url, cwd=dst)
    return dst


def done_pixels(d):
    return {int(os.path.basename(p)) for p in glob.glob(os.path.join(d, "pixels", "*")) if os.path.exists(os.path.join(p, "field_summary.json"))}


def publish(pix, outdir, tag):
    for k in range(8):
        d = clone_results("pub")
        dst = os.path.join(d, "pixels", str(pix)); shutil.rmtree(dst, ignore_errors=True)
        shutil.copytree(outdir, dst, ignore=shutil.ignore_patterns("clean_lcs.pkl.gz"))
        sh("git", "add", "-A", cwd=d)
        r = sh("git", "-c", "user.name=searchchev-bot", "-c", "user.email=bot@users.noreply.github.com", "commit", "-qm",
               f"pixel {pix} ({tag})", cwd=d)
        if sh("git", "push", "-q", "origin", f"HEAD:{RB}", cwd=d).returncode == 0: return True
        time.sleep(5 + 7 * k)
    return False


def main():
    shard, nsh, budget = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    t_end = time.time() + budget * 60
    cfg = json.load(open(os.path.join(here, "trigger", "run.json")))
    mode = cfg.get("mode", "full")
    prev = clone_results("prev"); done = done_pixels(prev)
    if mode == "test":
        todo = [p for p in cfg["test_pixels"]][shard::nsh]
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
        ok = publish(pix, out, f"run {os.environ.get('GITHUB_RUN_ID', 'local')} shard {shard}")
        print(f"pixel {pix}: {info['n_lc_fetched']} LCs, {info['stars_per_hour']:.0f} stars/h, "
              f"{info.get('n_candidates_raw')} raw candidates, published={ok}, {info['wall_s']/60:.1f} min", flush=True)
        if mode == "test":
            os.makedirs("artifacts", exist_ok=True); shutil.copy(os.path.join(out, "clean_lcs.pkl.gz"), f"artifacts/{pix}.pkl.gz")


main()
