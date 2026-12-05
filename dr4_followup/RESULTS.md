# What Gaia DR4 still missed (5 Dec 2026)

## Verdict
**No new variable star came out of this follow-up.** Of 6,843 vetted SearchChev stars, 76 are not flagged VARIABLE by DR4; none of them is one of our 38 new variables (all 38 are VARIABLE), and 34 of the 76 sit within 2" of another DR4 source that is VARIABLE. The re-search of DR4-unflagged stars has 0 NEW stars so far, and most of its PASS stars are probably light from a flagged close companion.

## Catalogue (`still_missed.py` -> `still_missed_catalogue.csv`)
| | NON_VARIABLE | POSSIBLE | no flag | total |
|---|---|---|---|---|
| known in the literature | 21 | 20 | 3 | 44 |
| not claimed as new | 20 | 11 | 1 | 32 |
| new | 0 | 0 | 0 | 0 |
| all | 41 | 31 | 4 | 76 |

* Without a DR4 VARIABLE neighbour within 2": 42 of 76 (25 known, 17 not claimed). These are the best estimate of periodic variables in our catalogue that DR4 misses. They are automated grade A/B detections, not individually re-proven, and this is not a count for the whole sky.
* The 76 have a shorter median period (0.69 d vs 1.35 d for the catalogue), similar amplitude (0.117 vs 0.119 mag) and median G 17.28 vs 16.91.

## Re-search of DR4-unflagged stars (`research_tally.py`; per-star table sealed in `research_stars.csv.age`)
* Tiles at the end of this run: 452 done of 5,233 (4,781 left); the search is still running.
* PASS: 26. 23 went through prior art, ZVAR and the DR4 light-curve check; 3 appeared while those ran and have only the neighbour test (all 3 have a VARIABLE neighbour).
* Prior art with the ZVAR answers added (23): 18 KNOWN_PERIOD, 5 KNOWN_OTHER_PERIOD, **0 NEW**.
* DR4's own G light curve: 18 of the 23 have at least 15 epochs; 2 show our period, 16 do not. Both of the 2 have a VARIABLE neighbour within 2".
* 21 of 26 have a DR4 VARIABLE source within 2". The other 5: 1 KNOWN_PERIOD, 4 KNOWN_OTHER_PERIOD, none confirmed by DR4 (4 testable). Three of these 5 share a period of 1.035 d, which points to a sampling artefact (my reading).

## Problems found
* **Re-search flaw:** `realsky.py` applies the 3" isolation cut among the unflagged targets only (`crossmatch(z, tgt)`), so a flagged neighbour is not seen. Later PASS stars need the neighbour test. The running workflow was left unchanged.
* The re-search ids are DR4 ids, but the prior-art checker treats ids as DR3. For stars whose DR3 id differs, the DR3-id lookups (Gaia DR3 tables, SCoPe) can miss. The DR4 light-curve check was fixed and re-run for this.
* The ZVAR source inside `priorart/run_check.py` fails (`TypeError`, duplicate `headers` argument in `common.http`). Verdicts here use the separate ZVAR workflow instead; the checker's own committed verdicts show UNVERIFIED where ZVAR was the only failure.

## White-dwarf candidates (9)
With ZVAR added: 8 have a published period matching ours at x0.5, x1 or x2 (ZVAR, SCoPe or Gaia), 1 has only a different period. DR4's light curve shows our period in 8 of 9. They are not new periods apart from possibly that one, which still needs a human look.
