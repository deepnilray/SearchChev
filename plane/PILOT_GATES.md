# Channel 2 (plane), region 1 pilot: pass/stop gate (fixed 13 Dec 2026, before any plane data)

Pilot: 20 HATS partitions with |b| < 15 deg, dec >= -25, 5e4-4e5 ZTF rows, chosen by seed 20261215 (`plane/plane.py`).
Detector: channel 1's frozen one, unchanged. A detection counts only when the contamination test calls it CLEAN.
Rates are (cheap-cut pass fraction) x (CLEAN fraction among the cheap-cut survivors the detector ran on), pooled over
tiles weighted by stars. PASS needs all three:

| Check | Gate | Minimum sample |
|---|---|---|
| False-alarm rate on matched constants (DR4 NON_VARIABLE, RUWE < 1.4, G 13-18.5, own a ZTF light curve) | <= 0.5% | 2000 evaluated, 100 run through the detector |
| Injected sinusoids in real crowded-field constants, semi-amplitude >= 0.05 mag, P 0.05-20 d, recovered CLEAN at the injected period (or half/double, 1%) | >= 50% | 200 injections, 100 run through the detector |
| VSX periodic stars (period given, periodic type, not uncertain) owned by a G 13-18.5 source, recovered CLEAN at the VSX period (or half/double) | >= 50% | 100 run through the detector |

Reported, not gated: DR4 VARIABLE stars of ZTF-visible classes recovered CLEAN; injection completeness by amplitude and
period; contamination verdict counts on target hits; VSX hits lost to the contamination test; DR4 epoch lookups.
SCoPe: the pilot uses VSX and DR4 known sets; SCoPe is checked on every hit by the prior-art step (DECISIONS.md).
If the gate stops, the reason goes to Deepnil and the method is redesigned before any full run.
