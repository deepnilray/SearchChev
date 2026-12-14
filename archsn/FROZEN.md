# Channel 21 freeze: archival supernovae in Gaia DR4 epoch photometry

Frozen on 13 December 2026 (UTC), before any DR4 light curve was opened by this channel.

frozen_code_sha: cc1f988c34dcc57e

This is `archsn.code_sha()`, the first 16 hex characters of the SHA-256 of `archsn/archsn.py`. The search phase refuses
to run any other code. Every later change is logged below as `deviation_code_sha:` with its date and reason.

## Question

Which supernovae and other one-off extragalactic transients did Gaia observe between 2014 and 2020 without its Science
Alerts announcing them? The alerts' external completeness for supernovae was 0.46 (Hodgkin et al. 2021, A&A 652, A76).

## Detector (constants in archsn.py)

- **Flare:** the source is seen over more than 730 d. There are 3 or more points brighter than the baseline by
  max(0.3 mag, 5 baseline sigma) and by 5 photon errors. They fall in 2 or more separate visits, all within 300 d.
  At least 10 baseline points lie outside the window minus 30 d and plus 150 d, and at most 5% of them are brighter
  than the baseline by 3 sigma.
- **Orphan:** the source is seen over 730 d or less, in 3 or more separate visits. After its brightest point it fades
  by at least 0.5 mag, with 3 or more points after the peak, a magnitude–time correlation of at least 0.6 and a
  positive slope.
- **Sky:** |b| ≥ 15°, outside the LMC (8° radius) and SMC (4° radius); median G ≤ 20.7; at least 6 epochs.

## Pilot gates (scored by gates.py, all three must pass before the search runs)

- **G1, injection:** generic supernova light curves are injected into a random fifth of quiet long light curves in the
  pilot files. Recovery must be at least 50% for peak contrast ≥ 0.75 mag with ≥ 3 epochs from 15 d before to 60 d
  after the peak.
- **G2, known objects:** Gaia-alerted supernovae (published class contains "SN") with ≥ 6 epochs at |b| ≥ 15° must be
  recovered at a rate of at least 50%, with at least 20 seen.
- **G3, shuffled time:** time-shuffled long light curves must give detections at a rate of 0.2% or less.

The pilot sample is the 60 bulk files holding the most supernova alerts (alerts drawn at seed 21) plus 60 random files
(seed 2121). Both lists were chosen before the detector ran on any of them.

Reported without a gate: the detection rate among Gaia-classified stars, detections per eligible light curve, and the
recovery curve against peak contrast.

## After the search (separate frozen step, written before candidates are opened)

Remove Gaia alerts, TNS, ALeRCE, ATLAS, ASAS-SN, SIMBAD and NED matches within 5", Milliquas AGN (nuclear flares go
to a separate list), and asteroids (SkyBoT at the flare epochs). Require a GLADE+ or Legacy Survey galaxy within 30".
Measure the offset from the host with the epoch astrometry. Classify with the transit-epoch BP/RP spectra. Candidates
stay sealed (age) until Deepnil has looked at them; he reports to TNS himself.

## Pilot result (13 Dec 2026, 214 files, 4.19 million eligible light curves)

- G1 injection recovery: 0.799 (310,561 injections), passed.
- G2 Gaia-alerted supernovae recovered: 32 of 39 (0.821), passed.
- G3 shuffled-time detections: 0.00022 (180 of 833,784), passed.

Recovery against peak contrast: 0% for 0.1–0.3 mag, 9% for 0.3–0.5, 47% for 0.5–0.75, 78% for 0.75–1.0, 83% for
1.0–1.5, 78% for 1.5–2.5. The full search was launched with the frozen code.

## Post-search rules (frozen 14 Dec 2026 03:20 UTC, before any candidate table was decrypted)

Candidates are decrypted only on the maintainer's machine; nothing unsealed is committed.

**Stage A (no network):**

| Group | Rule | Route |
|---|---|---|
| Known | `gaia_alert` true | Recovered list (a completeness check, never "new") |
| Host flare | Flare on a source with p_galaxy ≥ 0.5 and p_quasar < 0.5 | Supernova candidate list |
| Nuclear | Flare on a source with p_quasar ≥ 0.5 | Nuclear-transient list (TDE/AGN), reported separately |
| Orphan | Any orphan detection | Host check in stage B |
| Stellar | Flare on a source with p_galaxy < 0.1 and p_quasar < 0.1 | Stellar list (novae, CVs, microlensing, flare stars), outside this channel's supernova claim |
| Rest | Anything else | Stage B with the orphans |

**Stage B (per candidate, network):**
1. SIMBAD within 5": a supernova or known transient there makes it known. Any other object type is recorded.
2. SkyBoT at the peak epoch (JD = Gaia time + 2455197.5), radius 30": a known asteroid there rejects it.
3. Host for orphans and the rest: a Gaia DR4 galaxy candidate within 30" is required for the supernova list.

**Ranking:** peak contrast `dmag`, number of bright points, both sides of the baseline covered. A candidate is called
new only when it is absent from every source checked, each named, and only after Deepnil has looked at it.

## Deviations

- prep.py only (archsn.py and the freeze hash unchanged): the Gaia alerts index at gsaweb was unreachable, so
  supernova labels for G2 come from SIMBAD objects of type SN that carry a Gaia alert name (1,554 objects).
