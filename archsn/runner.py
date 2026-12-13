"""One shard of channel 21 on a GitHub runner.  Resumable: a file is done once <phase>/<file id>/done.json is on the
results branch.  Candidate tables are sealed (../seal.py) before they are committed; done.json (counts) stays public.
  python runner.py --phase pilot|search --shard K --nshards N --budget-min M --prep PREPDIR"""
import os, sys, re, json, time, random, shutil, argparse, subprocess, hashlib
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "dr4bulk")); sys.path.insert(0, ROOT)
BR = os.environ.get("ARCHSN_BRANCH", "archsn-results")

def fid(fn): return fn.split("/")[-1].replace("EpochPhotometry_", "").replace(".parquet", "")

def sh(cmd, cwd=None, check=True):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if check and r.returncode: raise RuntimeError(f"{cmd}: {r.stderr[-300:]}")
    return r

def clone(url, dest):
    shutil.rmtree(dest, ignore_errors=True)
    r = sh(["git", "clone", "-q", "--depth", "1", "--branch", BR, url, dest], check=False)
    if r.returncode:   # first ever run: create the orphan results branch
        os.makedirs(dest); sh(["git", "init", "-q"], cwd=dest); sh(["git", "remote", "add", "origin", url], cwd=dest)
        sh(["git", "checkout", "-q", "--orphan", BR], cwd=dest)
        open(os.path.join(dest, "README.md"), "w").write("SearchChev channel 21 (archival supernovae) results. Candidate tables are sealed.\n")
        sh(["git", "add", "README.md"], cwd=dest)
        sh(["git", "-c", "user.name=searchchev-bot", "-c", "user.email=bot@users.noreply.github.com", "commit", "-qm", "init"], cwd=dest)

def done_ids(url, sub):
    """Files already finished in this phase, plus files that failed twice before (rerun those by hand)."""
    clone(url, "pubtmp"); out = set()
    for s_, mark in ((sub, "done.json"), ("failed", "failed.json")):
        d = os.path.join("pubtmp", s_)
        if os.path.isdir(d): out |= {x for x in os.listdir(d) if os.path.exists(os.path.join(d, x, mark))}
    return out

def file_list(phase, prep):
    if phase == "pilot":
        return [l.split("\t")[1].strip() for l in open(os.path.join(prep, "pilot_files.txt")) if l.strip()]
    fs = [l.split("\t")[0].strip().lstrip("./") for l in open(os.path.join(ROOT, "dr4bulk", "epoch_files.txt")) if l.strip()]
    random.Random(2026).shuffle(fs)          # spread early output over the whole sky
    return fs

def publish(url, items, tag):
    for k in range(8):
        clone(url, "pubtmp")
        for ph, i, loc in items:
            dst = os.path.join("pubtmp", ph, i); shutil.rmtree(dst, ignore_errors=True); shutil.copytree(loc, dst)
        sh(["git", "add", "--"] + [os.path.join(ph, i) for ph, i, _ in items], cwd="pubtmp")
        c = sh(["git", "-c", "user.name=searchchev-bot", "-c", "user.email=bot@users.noreply.github.com", "commit", "-qm", f"{tag}: +{len(items)} files"], cwd="pubtmp", check=False)
        if c.returncode and "nothing to commit" in (c.stdout + c.stderr): return True
        if sh(["git", "push", "-q", "origin", "HEAD:" + BR], cwd="pubtmp", check=False).returncode == 0: return True
        time.sleep(random.uniform(5, 30))
    return False

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--phase", required=True); ap.add_argument("--shard", type=int, required=True)
    ap.add_argument("--nshards", type=int, required=True); ap.add_argument("--budget-min", type=float, default=330)
    ap.add_argument("--prep", required=True); ap.add_argument("--batch", type=int, default=10); a = ap.parse_args()
    t_start = time.time()
    import archsn, dr4bulk, seal
    if a.phase == "search":
        fz = open(os.path.join(HERE, "FROZEN.md")).read() if os.path.exists(os.path.join(HERE, "FROZEN.md")) else ""
        if archsn.code_sha() not in re.findall(r"(?:frozen|deviation)_code_sha:\s*([0-9a-f]{16})", fz):
            sys.exit(f"REFUSED: archsn.py {archsn.code_sha()} is not frozen (see FROZEN.md)")
    token = os.environ.get("GH_TOKEN", ""); repo = os.environ.get("GITHUB_REPOSITORY", "deepnilray/SearchChev")
    url = f"https://x-access-token:{token}@github.com/{repo}.git" if token else f"https://github.com/{repo}.git"
    alerts = pd.read_csv(os.path.join(a.prep, "alerts.csv"), dtype={"cls": str, "name": str}); alerts["cls"] = alerts.cls.fillna("")
    allf = file_list(a.phase, a.prep)
    dr4bulk.PROCESSED = set(file_list("search", a.prep)) if a.phase == "search" else set(allf)
    done = done_ids(url, a.phase)
    todo = [f for k, f in enumerate(allf) if k % a.nshards == a.shard and fid(f) not in done]
    print(f"shard {a.shard}/{a.nshards} {a.phase}: {len(todo)} files to do, {len(done)} done overall, code {archsn.code_sha()}", flush=True)
    tag = f"{a.phase}_{os.environ.get('GITHUB_RUN_ID', 'local')}_{a.shard}"; batch = []
    for fn in todo:
        if time.time() - t_start > a.budget_min * 60: print("time budget reached", flush=True); break
        i = fid(fn); out = os.path.join("work", i)
        for attempt in (1, 2):
            shutil.rmtree(out, ignore_errors=True)
            try:
                archsn.process(fn, out, pilot=a.phase == "pilot", alerts=alerts)
                seal.seal_files([os.path.join(out, f) for f in os.listdir(out) if not f.endswith(".json")]); break
            except Exception as e:
                print("file failed", i, attempt, repr(e)[:300], flush=True)
        else:
            shutil.rmtree(out, ignore_errors=True); os.makedirs(out)
            json.dump({"file": fn, "failed": True}, open(os.path.join(out, "failed.json"), "w")); batch.append(("failed", i, out)); continue
        batch.append((a.phase, i, out))
        if len(batch) >= a.batch:
            if not publish(url, batch, tag): sys.exit("PUBLISH FAILED")
            for _, _, loc in batch: shutil.rmtree(loc, ignore_errors=True)
            batch = []
    if batch and not publish(url, batch, tag): sys.exit("PUBLISH FAILED")
    print(f"shard finished in {round((time.time() - t_start) / 60, 1)} min", flush=True)

if __name__ == "__main__": main()
