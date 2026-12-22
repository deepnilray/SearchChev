"""Turn extracted template spectra into the companion library templates.npz."""
import numpy as np
import detect


def spt_number(cls):
    """M0 -> 0 ... L0 -> 10 ... T0 -> 20."""
    return {"M": 0, "L": 10, "T": 20}[cls[0]] + float(cls[1:])


def build(entries, out):
    """entries: (name, class, rows). Keeps spectra with median S/N >= 15 in >= 90 bins."""
    names, spt, flux = [], [], []
    l = detect.centres(102)
    ref = (l > 1.0) & (l < 2.4)
    for name, cls, rows in entries:
        ls, y, e, _ = detect.spectrum(rows, 102)
        if len(ls) < 90 or np.median(y / e) < 15:
            continue
        f = np.interp(np.log(l), np.log(ls), y)
        names.append(name)
        spt.append(spt_number(cls))
        flux.append(np.clip(f, 0, None) / f[ref].mean())
    np.savez(out, names=np.array(names), spt=np.array(spt), l=l, flux=np.array(flux))
    return names, spt
