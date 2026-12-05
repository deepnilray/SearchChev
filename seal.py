"""Encrypt result files before they are published (age format, pyrage). Usage: python seal.py DIR [DIR ...]
Every file under DIR except *.json and *.age is replaced by FILE.age, encrypted to the public key in SEAL_RECIPIENT.
Decrypt with the private key (kept off GitHub):  age -d -i key.txt FILE.age > FILE   or  python seal.py --open KEY DIR"""
import os, sys, pyrage
ROOT = os.path.dirname(os.path.abspath(__file__))
def seal(d):
    rcpt = pyrage.x25519.Recipient.from_str(open(os.path.join(ROOT, "SEAL_RECIPIENT")).read().strip())
    for base, _, files in os.walk(d):
        if "/.git" in base: continue
        for f in files:
            p = os.path.join(base, f)
            if f.endswith((".json", ".age")) or f.startswith("."): continue
            open(p + ".age", "wb").write(pyrage.encrypt(open(p, "rb").read(), [rcpt])); os.remove(p)
def seal_files(files):
    rcpt = pyrage.x25519.Recipient.from_str(open(os.path.join(ROOT, "SEAL_RECIPIENT")).read().strip())
    for p in files:
        if p.endswith(".age") or not os.path.isfile(p): continue
        data = open(p, "rb").read()
        open(p + ".age", "wb").write(pyrage.encrypt(data, [rcpt])); os.remove(p)
def unseal(key, d):
    ident = [pyrage.x25519.Identity.from_str(l.strip()) for l in open(key) if l.startswith("AGE-SECRET-KEY")]
    for base, _, files in os.walk(d):
        for f in files:
            if f.endswith(".age"):
                p = os.path.join(base, f); open(p[:-4], "wb").write(pyrage.decrypt(open(p, "rb").read(), ident))
if __name__ == "__main__":
    if sys.argv[1] == "--files": seal_files(sys.argv[2:])
    elif sys.argv[1] == "--open": [unseal(sys.argv[2], d) for d in sys.argv[3:]]
    else: [seal(d) for d in sys.argv[1:]]
