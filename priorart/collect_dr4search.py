"""Collect the PASS rows of the DR4 re-search into priorart/in_dr4search.csv (the BEFORE file for run_check.py).

Reads every dossier.csv on the results branch (default origin/realsky-dr4-results, via `git show`, after a fetch) or in a
local directory (--dir), keeps verdict == PASS, and writes source_id, ra, dec, period_d (= the dossier `period`, the
period of the search itself) plus G and auto_grade and the dossier path. Stars already in the file are kept; new ones
are appended, so a re-run only adds. source_id is read as text: the dossiers hold 19-digit ids that a float parse corrupts.

usage: python priorart/collect_dr4search.py [--branch origin/realsky-dr4-results] [--dir DIR] [--out priorart/in_dr4search.csv]"""
import argparse
import glob
import io
import os
import subprocess

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
COLS = ["source_id", "ra", "dec", "period_d", "G", "auto_grade", "dossier"]


def pass_rows(text, origin):
    d = pd.read_csv(io.StringIO(text), dtype={"source_id": str})
    d = d[d.verdict == "PASS"]
    if not len(d):
        return pd.DataFrame(columns=COLS)
    o = pd.DataFrame(dict(source_id=d.source_id.astype("int64"), ra=d.ra.astype(float), dec=d.dec.astype(float),
                          period_d=d.period.astype(float), G=d.G if "G" in d else None,
                          auto_grade=d.auto_grade if "auto_grade" in d else None, dossier=origin))
    return o[COLS]


def from_git(branch, cwd=HERE):
    """Every dossier.csv on `branch` (repository-wide: --full-tree, so it works from any sub-directory)."""
    if branch.startswith("origin/"):
        subprocess.run(["git", "fetch", "-q", "origin", branch.split("/", 1)[-1]], cwd=cwd, check=False)
    files = subprocess.run(["git", "ls-tree", "-r", "--full-tree", "--name-only", branch], cwd=cwd, capture_output=True, text=True,
                           check=True).stdout.splitlines()
    sealed = [x for x in files if x.endswith("dossier.csv.age")]
    if sealed:
        key = os.environ.get("AGE_KEY_FILE") or os.path.expanduser("~/searchchev_age_key.txt")
        if not os.path.exists(key):
            raise SystemExit(f"{len(sealed)} sealed dossiers on {branch} and no key (set AGE_KEY_FILE); refusing to skip them")
        import pyrage
        ids = [pyrage.x25519.Identity.from_str(l.strip()) for l in open(key) if l.startswith("AGE-SECRET-KEY")]
    for f in sorted(x for x in files if x.endswith("dossier.csv") or x.endswith("dossier.csv.age")):
        if f.endswith(".age"):
            raw = subprocess.run(["git", "show", f"{branch}:{f}"], cwd=cwd, capture_output=True, check=True).stdout
            yield f, pyrage.decrypt(raw, ids).decode()
        else:
            yield f, subprocess.run(["git", "show", f"{branch}:{f}"], cwd=cwd, capture_output=True, text=True, check=True).stdout


def from_dir(d):
    for f in sorted(glob.glob(os.path.join(d, "**", "dossier.csv"), recursive=True)):
        yield f, open(f).read()


def merge(old, new):
    """Union keeping existing rows (and their order) and their values; blank cells of existing rows are filled from the
    dossier, and new stars are appended."""
    new = new.drop_duplicates("source_id")
    if old is None or not len(old):
        return new.reset_index(drop=True)
    filled = old.set_index("source_id").combine_first(new.set_index("source_id").reindex(old.source_id)).reset_index()
    filled = filled[list(old.columns) + [c for c in filled.columns if c not in old.columns]]
    add = new[~new.source_id.isin(old.source_id)]
    return pd.concat([filled, add], ignore_index=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--branch", default="origin/realsky-dr4-results")
    ap.add_argument("--dir")
    ap.add_argument("--out", default=os.path.join(HERE, "in_dr4search.csv"))
    a = ap.parse_args()
    parts = [pass_rows(t, f) for f, t in (from_dir(a.dir) if a.dir else from_git(a.branch))]
    new = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=COLS)
    old = pd.read_csv(a.out, dtype={"source_id": "int64"}) if os.path.exists(a.out) else None
    out = merge(old, new)
    for c in COLS:
        if c not in out:
            out[c] = None
    extra = [c for c in out.columns if c not in COLS]
    out = out[COLS + extra]
    out.to_csv(a.out, index=False)
    print(f"{len(new)} PASS rows found, {len(out)} stars in {a.out} ({len(out) - (0 if old is None else len(old))} new)")


if __name__ == "__main__":
    main()
