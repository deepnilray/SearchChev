# Review log

## Round 1 (28 Nov, Sonnet + Opus hostile referees)
See CHECKLIST.md section R (fixed: abstract definitions, vetting text = code, ZVAR, Table 1, SCoPe/injection wording,
references; rejected: "ERROR counted as known" (0 cases)).

## Round 2 (29 Nov, Opus hostile referee, data + code access)
Verified by the referee: Table 1 sums, SF macros reproduce from sf-rerun rows, constants match code, EA/EW counts, ranges.
Fixed:
1. Table A1 period of 144104918810873600 -> 0.24063 d (refined; 0.4813 d was 2P).
2. Table 3 (class recall) labelled as coming from the run that preceded the matched rerun.
3. DR4 section: prediction concerns the 5,778 deposited v1 stars; 550 of 1,156 sampled pairs; paired McNemar tests and
   trend tests per the 29 Nov amendment; amendment cited.
4. Table 1 dated (search frozen 27 Nov; vetting and prior-art complete 29 Nov); abstract cites the deposited v1.
5. Contamination rule made uniform: a saturated neighbour within 25" is a flag, the light-curve inspection decides
   (stated in Contamination checks). Batch 2: 3283394612510067840 -> NEW (clear in g and r); 5681662083822668544 -> WEAK.
   New total 38.
6. Isolation statement made exact ("in the partition within 3 arcsec").
7. Stale source comment removed; "pre-registered" removed from the Table 1 row.
8. "New" defined (not listed as variable in any published catalogue; ZVAR periodograms reported alongside).
9. SCoPe training set described (manually constructed from existing catalogues).
Not changed: C_sup's 22 stars without a search-time record count as unsupported (conservative, ~0.1 pt); narrow-eclipse
limitation already stated in the injection subsection.
Open (release gate): ZVAR check of the 6 batch-2 new stars (macros print ?? until done).
