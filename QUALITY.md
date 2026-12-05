# SearchChev quality gates

Every search must pass all of these before any of its results enter a paper, a VSX submission or a public post.

1. **Injection-recovery.** Synthetic signals (periodic, dips, long-term trends, outbursts) are injected into real light
   curves; completeness is reported as a function of amplitude, period and magnitude.
2. **Known-object recovery.** On sealed test fields the search recovers catalogued objects at their catalogued
   parameters; the recovery rate is reported.
3. **Frozen rules.** Thresholds, test fields and selection rules are committed (FROZEN.md in the search folder, with
   hash) before the full run on real data. Changes after freezing are logged as deviations.
4. **Independent code review.** A reviewer with no stake in the results reads the code and outputs for errors only;
   every finding is fixed or answered in REVIEW.md before the full run.
5. **Unit tests.** pytest for period finding, alias rejection, catalogue matching and the verdict logic, run in GitHub
   Actions on every change.
6. **Before/after files.** `*_raw.csv` (search output, never edited) and `*_checked.csv` (one column per prior-art
   source, raw responses in an evidence file). Verdicts: NEW, KNOWN_PERIOD, KNOWN_OTHER_PERIOD, UNVERIFIED (any source
   failed; never counted as new).
7. **Reproducibility.** Every number in a paper comes from a script run on frozen files; code archived with a DOI.
8. **Hostile referee review** of each paper, errors only, before submission. No claim without evidence.
