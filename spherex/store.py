"""Results branch: a second git worktree that shards commit into."""
import os, subprocess, time

BRANCH = "spherex-mwd-results"


def git(d, *args, check=True):
    r = subprocess.run(["git", "-C", d, *args], capture_output=True, text=True)
    if check and r.returncode:
        raise IOError(f"git {args[0]} failed: {r.stderr.strip()[-200:]}")
    return r.returncode


def push(d, message, tries=8):
    """Commit everything in the worktree d and push, rebasing on other shards."""
    git(d, "add", "-A")
    if git(d, "diff", "--cached", "--quiet", check=False):
        git(d, "commit", "-q", "-m", message)
    for a in range(tries):
        if not git(d, "pull", "--rebase", "-q", "origin", BRANCH, check=False) and \
                not git(d, "push", "-q", "origin", f"HEAD:{BRANCH}", check=False):
            return
        git(d, "rebase", "--abort", check=False)
        time.sleep(5 * (a + 1) + os.getpid() % 7)
    raise IOError("could not push results")
