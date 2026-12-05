"""Download VSX periodic variables at dec < -30 (VizieR B/vsx/vsx, CfA mirror, idia mirror as fallback) in RA slices.
Keeps entries with a period and an amplitude (min - max) >= 0.08 mag, max mag 11.5-19.5.  Output: validation/vsx_south.csv"""
import io, sys, time, requests, pandas as pd
MIRRORS = ["https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", "https://vizier.idia.ac.za/viz-bin/asu-tsv"]
def get(ra0, ra1):
    q = (f"-source=B/vsx/vsx&-out=OID,Name,RAJ2000,DEJ2000,Type,max,min,Period,l_Period&-out.max=unlimited&Period=>0"
         f"&DEJ2000=<-30&RAJ2000=>={ra0}&RAJ2000=<{ra1}").replace(">", "%3E").replace("<", "%3C")
    for k in range(8):
        for m in MIRRORS:
            try:
                r = requests.get(m + "?" + q, timeout=300); r.raise_for_status()
                lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
                if len(lines) < 2: raise RuntimeError("no header")
                return pd.read_csv(io.StringIO("\n".join([lines[0]] + lines[2:])), sep="\t", skipinitialspace=True) if len(lines) > 2 else None
            except Exception as e:
                print("retry", ra0, m, repr(e)[:100], flush=True); time.sleep(10 * (k + 1))
    raise RuntimeError("VSX download failed")
parts = []
for a in range(0, 360, 10):
    d = get(a, a + 10)
    if d is not None: parts.append(d); print(a, len(d), flush=True)
D = pd.concat(parts, ignore_index=True)
for c in D.columns: D[c] = D[c].astype(str).str.strip() if D[c].dtype == object else D[c]
for c in ("RAJ2000", "DEJ2000", "max", "min", "Period"): D[c] = pd.to_numeric(D[c], errors="coerce")
D = D.drop_duplicates("OID"); n0 = len(D)
D = D[(D.Period > 0) & ((D["min"] - D["max"]) >= 0.08) & (D["max"] > 11.5) & (D["max"] < 19.5)]
print(n0, "->", len(D)); D.to_csv(sys.argv[1] if len(sys.argv) > 1 else "validation/vsx_south.csv", index=False)
