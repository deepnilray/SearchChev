"""Re-encrypt sealed result files to a second recipient after a workspace reset.
Plaintext stays in memory: each group is packed into a tar in RAM and sealed. Logs carry counts only."""
import io, os, sys, tarfile, pathlib
import pyrage
from pyrage import x25519

KEYS = [x25519.Identity.from_str(l.strip()) for l in os.environ.get("SEARCHCHEV_AGE_KEY", "").splitlines()
        if l.strip().startswith("AGE-SECRET-KEY")]
if not KEYS:
    sys.exit("no key")
RCPT = [x25519.Recipient.from_str(open("recipient.txt").read().strip())]
out = pathlib.Path("out"); out.mkdir()
GROUPS = {
    "engine": ("engine", lambda p: True),
    "archsn": ("archsn", lambda p: not p.startswith(("search/", "pilot/"))),
    "xray": ("xray", lambda p: True),
    "century": ("century", lambda p: True),
    "realsky": ("realsky", lambda p: True),
    "dr4bulk": ("dr4bulk", lambda p: p.endswith(("candidates_raw.csv.age", "events_raw.csv.age"))),
}
bad_total = 0
for name, (root, keep) in GROUPS.items():
    root = pathlib.Path(root); buf = io.BytesIO(); n = bad = 0
    with tarfile.open(fileobj=buf, mode="w:gz") as t:
        for f in sorted(root.rglob("*.age")):
            rel = f.relative_to(root).as_posix()
            if not keep(rel):
                continue
            try:
                data = pyrage.decrypt(f.read_bytes(), KEYS)
            except Exception:
                bad += 1; continue
            ti = tarfile.TarInfo(rel[:-4]); ti.size = len(data); t.addfile(ti, io.BytesIO(data)); n += 1
    (out / f"{name}.tar.gz.age").write_bytes(pyrage.encrypt(buf.getvalue(), RCPT))
    bad_total += bad
    print(name, "files", n, "undecryptable", bad)
