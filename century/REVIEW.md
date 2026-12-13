# Independent error-only review (century/)

## Review 1, 12 Dec 2026 (fresh Opus reviewer, before any Actions run)
Scope: common.py, samples.py, fetch.py, model.py, tests, push_result.sh, century.yml, PLAN.md. The reviewer ran
model.py end to end on synthetic shards (1,680 stars) and the unit tests (39/39 incl. dasch/tests).

Definite errors and fixes:
1. Limit-distance bin used the point's own residual (lim - (L + r)), so ~20 % of a real offset was corrected away while
   injection (on fixed bins) could not see it. Fixed: bin on lim - L.
2. Gate pooled linear and step, fades and brightenings. Fixed: gate uses the weakest of the four (kind x sign) rates.
3. Injection hosts had an extra |z| < 3 cut not in PLAN.md (optimistic). Fixed: hosts = testable and unflagged.
4. Role string "null" reads back as NaN in pandas. Fixed: role "comparison".
5. Crash on empty injection set. Fixed: guarded.
6. TAP queries had no MAXREC and could be truncated silently. Fixed: MAXREC 200000, error if reached; Gaia window
   narrowed to the hint +/- 1.8 mag.
7. summary.json carried flag and episode fields for named stars. Fixed: named-star blocks (KIC 8462852 and the
   published trend stars, all already in the literature) keep only the reproduction fields (raw slopes, D, S, zD, zS);
   no flag or episode fields. All per-star tables are sealed.

Probable errors and fixes:
- Unsealed light-curve artifacts could rebuild the star table: retention cut to 7 days (DASCH data are public; the
  sealed product is the derived list).
- Own-data leaks into scoring: point scatter now from the other fold only. Twin locations still use other-fold
  stars whose corrections came from this fold; the effect is a second-order shift (<1 % of the correction) and is
  accepted and stated here.
- Stars without 5 twins: now scored with separate scale tables (location method "fold_bin"), and false alarms are
  reported per method.
- One failing member lost a whole field: member errors are now caught per member.
- Duplicate plates now keep a frozen-clean detection first.
- Correction tables now carry series names.
- Test renamed (test_corrections_remove_series_epoch_offset): it checks offset removal, not fold separation.

## Review 2 (2026-12-13): calib05.py, the build() refactor of model.py, century-calib.yml
Independent error-only review (Opus). No definite errors. Probable issues noted: the Menzel-gap veto caps step recovery near
0.55-0.6 (stated in the calib05 docstring, kept by design); the fold-0 stability thresholds use fold-1 stab values (minor);
the century-search concurrency group keeps one pending run, so century.yml and century-calib.yml are never launched
while either is pending; testable now precedes thrE/flag in stars_phase1.csv (values unchanged); episodes are not caught
by the 0.5 mag rule (reported, not gated).

## Review 3 (2026-12-13): FROZEN.md, confirmation mode of calib05.py, testfields.py, century-confirm.yml
Independent error-only review (Opus). No definite errors. Probable issues fixed before the freeze: the gate now needs
every fetch shard done (shard metadata written to confirm.json); FROZEN.sha256 also covers the dasch/ modules imported
and the confirmation workflow that carries `--frozen 6,0.25,9,11`; Phase 1 stars are removed from the test fields by
source id (model.build exclude), since a 2 deg field cone can reach past a 3 deg target separation; NaN rows dropped
from the Phase 1 target list; FROZEN.md now states the fold-bin location fallback and that stars without era scatter
are never flagged.
