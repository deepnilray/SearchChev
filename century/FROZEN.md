# Century search: frozen rule, controls and test fields

Frozen on 2026-12-13, before the confirmation run on fresh fields and before any all-sky run. Nothing here changes after
the confirmation run starts. The SHA-256 of this file and of the code it names is in `FROZEN.sha256`, and the files hashed are
FROZEN.md, the century code (calib05.py, model.py, fetch.py, common.py, testfields.py), the dasch/ modules it imports
(analysis.py, catalogs.py, dasch_api.py) and the confirmation workflow, which carries the frozen parameters
`--frozen 6,0.25,9,11`. Every later century workflow checks it (`sha256sum -c century/FROZEN.sha256`) before running.

## History that led here
1. Phase 1 (run 48967380885, PLAN.md gate, 0.2 mag): NO-GO. Raw DASCH century trends reproduced as artefacts; after the
   systematics model, KIC 8462852 is consistent with constant; 0.2 mag changes are recovered 6-33 % at G <= 12 and the
   false-alarm rate is 0.56 %.
2. 0.5 mag rule (calib05.py, run 49156827922, picked on fold 0, validated on fold 1): NO-GO for the pre-registered gate,
   which also required sudden steps. Validation: false alarms 0.04 %, linear 0.5 mag changes recovered 83 % at G <= 12,
   steps 36 %. By G (both folds): linear 0.5 mag recovered 97 % at G 9-10, 96 % at G 10-11, 16 % at G 11-12.
3. Deepnil chose (2026-12-13) a search for gradual changes only, at G 9-11. Because that scope was chosen after seeing
   the validation numbers, it is confirmed here on fresh fields before any all-sky run.

## Scope
Gradual (century-long) fades and brightenings of at least 0.5 mag per century, in stars with Gaia G from 9.0 to 11.0
(9.0 <= G < 11.0). Sudden steps, steps in the Menzel gap and single episodes are outside the claimed completeness; any
such star that the rule flags is still vetted and reported, never counted toward completeness.

## Rule (calib05.py at the hash below)
Systematics model: model.build() unchanged from Phase 1 (per-plate leave-one-out zero point on catalogue B and BP-RP,
cross-fitted series x epoch-block, colour, magnitude, radius and limit corrections, twins of +-0.5 mag in G and +-0.2 in
BP-RP, scale from comparison stars of the other fold). A star with fewer than 5 evaluated twins takes its location
from the median of comparison stars of the other fold in its G bin. A star whose eras both have fewer than 10 points
has no era scatter and counts as unstable (never flagged).
A star is flagged when all of these hold:
- size: (|zD| >= 6 and |D - locD| >= 0.25 mag) or (|zS| >= 6 and |S - locS| >= 0.25 mag per century);
- stable within each era: era scatter about the better of a straight line and a single break <= the 99.5 % quantile of
  comparison stars of the other fold, per G bin with >= 200 stars, else per fold;
- not aligned with the Menzel gap: best single break outside [1951.0, 1971.5], or the straight line fits better;
- 9.0 <= G < 11.0.
Z = 6 and DMIN = 0.25 come from the fold-0 grid of run 49156827922 and are not changed again.

## Controls
- Comparison stars in every field (all non-target stars), split into two folds by source id; each star is scored only
  against the other fold.
- Twins: at least 5 stars within 0.5 mag in G and 0.2 in BP-RP in the same field set the location of D and S.
- Injection-recovery in every run on testable comparison stars: linear, step and single-episode signals of 0.3, 0.5,
  0.7 and 1.0 mag, fades and brightenings, injected into the real light curves.
- False-alarm rate is measured on testable comparison stars in the same run.

## Test fields (fresh, for the confirmation run)
testfields.py at the hash below: Gaia DR3 stars with G 9.5-10.5 in random_index order (random_index < 2e7), each more
than 3 deg from every Phase 1 target and from every test target kept before it, until 600 targets; two shards by RA.
The fields and light curves come from fetch.py at the hash below (same cuts as Phase 1). Every star that was in a
Phase 1 shard (run 48967380885, by Gaia source id) is removed from the test fields before scoring (model.build exclude),
so no star that helped set Z and DMIN takes part in the confirmation.

## Confirmation gate (decided before the run)
GO if every fetch shard finished, and over both folds and 9.0 <= G < 11.0:
- the false-alarm rate on testable comparison stars is <= 0.2 %, and
- linear 0.5 mag per century changes are recovered >= 50 % for fades and for brightenings separately.
NO-GO stops the search and is reported with its numbers.

## After a GO
Phase 2 (Gaia XP synthetic photometry in the plate passband, Raouph & Schrimpf 2026, A&A 707, A7) gives a third,
Gaia-era epoch used only in vetting. Phase 3 runs the frozen rule all-sky over 9.0 <= G < 11.0, densest DASCH coverage
first. Every flagged star gets: per-series consistency of the change (a change carried by one plate series alone is
UNVERIFIED), inspection of the light curve and its twins, the Gaia-era check, and a prior-art check (VSX, SIMBAD,
ASAS-SN, ZTF, ATLAS, Gaia DR3 variability, literature). Candidate lists are sealed with seal.py before they are
committed. No star is called a discovery.
