"""Re-encrypt sealed SearchChev files to a second age recipient (archsn/keys/rekey_recipient.txt).
Used after a workspace reset lost the local copy of the master key: the master key stays only in the
GitHub secret SEARCHCHEV_AGE_KEY; outputs are readable only by the holder of the new recipient's key.
Nothing is written in plaintext to disk; only .age files leave this script."""
import os, sys, pathlib, pyrage
ids = [pyrage.x25519.Identity.from_str(l.strip()) for l in os.environ["SEARCHCHEV_AGE_KEY"].splitlines() if l.strip().startswith("AGE-SECRET-KEY")]
rcpt = pyrage.x25519.Recipient.from_str(open("archsn/keys/rekey_recipient.txt").read().strip())
out = pathlib.Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
n = 0; bad = 0
for p in sys.argv[2:]:
    p = pathlib.Path(p)
    if not p.exists() or not p.name.endswith(".age"):
        print("skip", p); continue
    try:
        data = pyrage.decrypt(p.read_bytes(), ids)
    except Exception:
        print("FAILED", p); bad += 1; continue
    dst = out / (str(p).replace("/", "__"))
    dst.write_bytes(pyrage.encrypt(data, [rcpt])); n += 1
    print("rekeyed", p, len(data))
print("files", n, "failed", bad)
if n == 0 or bad: sys.exit(1)
