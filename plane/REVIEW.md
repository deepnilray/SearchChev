# Channel 2 (plane): independent error-only review

Review of the pilot code (plane/plane.py, plane/pilot.py, plane-pilot.yml) before any data, 13 Dec 2026.
Twelve findings, all fixed before the pilot launches.

| # | Finding | Fix |
|---|---------|-----|
| 1 | gate job's needs lacked `tiles`, so its condition read an absent result | `needs: [tiles, tile]` |
| 2 | workflow token had no write permission for the results branch | `permissions: contents: write` |
| 3 | share needed to explain a signal came from the 5-95% magnitude range, inflated by noise | uses the fitted semi-amplitude at the found period (shows_period) |
| 4 | neighbours and ZTF owners across a partition edge are not read | stars within 7" of the edge are left out of the pilot (`interior`); the full run reads a margin (deviation D3) |
| 5 | `AS G` alias may come back case-folded from TAP | select `phot_g_mean_mag`, lower-case all columns, rename in pandas |
| 6 | BP-RP clipped at 4.0, beyond the polynomials' fit range | clipped at 2.75; redder stars get r brighter by 0.5 mag per extra mag (gives red neighbours more light, so more blends are tested) |
| 7 | a truncated Gaia query would pass silently | raise when rows reach maxrec |
| 8 | a neighbour was "cleared" by any light curve without the period, even one too noisy to show it; BLEND_DR4 did not compare amplitudes | `could_detect`: the light curve must show the needed amplitude at 5 sigma of a sinusoid fit; DR4 period match is a blend only if the neighbour's flux amplitude x PSF weight is at least half the target's, otherwise CONTAM_POSSIBLE |
| 9 | star-level files (candidates, part json with source ids) uploaded unsealed in a public repo | part json carries no source ids; candidate files sealed in each tile job before upload |
| 10 | epoch prefetch unbudgeted; targets got a small time share | prefetch stops at the job deadline less 10 min (rest are CONTAM_UNVERIFIED); targets take 75% of what remains after calibration, calibration shares cut |
| 11 | RA wrap at 0/360 in neighbours() | separation uses wrapped RA difference |
| 12 | false-alarm rate counted only CLEAN hits, while CONTAM_* hits go on to prior-art | every hit except BLEND_DR4/BLEND_ZTF goes forward and counts in the false-alarm rate and recoveries; CLEAN-only figures reported beside them |

Known limit noted by the review and kept: injections add signal to the target only, so the pilot does not measure how
often a real variable is wrongly rejected as a blend. The VSX and DR4-known recoveries include that loss, and the report
lists known variables lost to each contamination verdict.

Tests: plane/tests/test_plane.py, 14 pass (new: colour clip, RA wrap, could_detect, interior, weak and noisy DR4 cases,
forwarded-hit false-alarm rate).
