# DECISIONS.md: decisions taken without asking Deepnil

Standing rule (Deepnil, 13 Dec 2026, top of EXHAUSTIVE.md): decide every technical choice per QUALITY.md, log it here as
a dated line (choice, reason, what it could cost). Ask Deepnil only about emails, uploads he must make, money, or anything
irreversible on public record. Newest first.

- 13 Dec 2026, channel 7 version 2. Choice: red-noise-corrected S/N (S/N divided by beta from nightly means of points
  away from the box and a possible secondary eclipse); reject when one night holds over half the in-box signal or fewer
  than 10 nights constrain beta; one frequency grid per trial duration (about half the BLS cost); threshold set on at least
  2000 dev constants over 4 parallel dev jobs, stop before the sealed tiles if fewer; fresh tiles (seed 20261214); gates
  unchanged. Reason: the first pilot failed on 1.52% false alarms from a threshold set on only 192 constants, and most
  false alarms were single-night excursions and correlated noise. Cost: red-noise correction lowers S/N for real shallow
  eclipses in noisy stars, so recovery of 0.03-0.1 mag eclipses may drop; the gate measures it. Re-pilot launches after
  the 1b gate (at most 2 new channels at once).
- 13 Dec 2026, channel 8 version 2. Choice: add two event statistics (largest one-sided run of nightly z over windows of
  1, 3, 10, 30 d, nightly z rescaled by the robust night-to-night scatter) and score = max(old second-largest z, event z);
  gates unchanged; re-pilot on 4 fresh dev tiles and 2 fresh sealed tiles (seed 20261214). Reason: the first pilot missed
  dips (8%) and outbursts (12%) because whole-light-curve statistics barely move for a few-night event. Cost: the max over
  more statistics raises the score of noisy constants; the threshold is re-set on dev constants, so the false-alarm rate
  stays at the target, but sensitivity to slow variability may drop slightly.
- 13 Dec 2026, channel 3 launched (dr4bulk search phase, 3 runners) on the version-1 frozen code. Reason: the code and
  its validation (run 48776739103) are unchanged; runners are free. Cost: none beyond runner time.
- 13 Dec 2026, channels 3 and 12 exempt from the lunar windows (recorded in EXHAUSTIVE.md by main-Claude the same day);
  implemented by restoring dr4bulk's version-1 frozen code (hash 3e9d3de055e711b1), which already rejects the Gaia
  scanning-law aliases (6 h spin and harmonics, 63 d precession, 1 d, 1 yr). Reason: Gaia has no moonlight or daily
  sampling, so the windows only remove real stars (0.29% of log period). Cost: if a lunar systematic did exist in Gaia
  data it would pass; the prior-art and contamination checks still apply to every hit.
- 13 Dec 2026, channel 1b gate: false-alarm rate on matched constants <= 0.5% on >= 2000 processed constants (an upper
  bound, since these constants are the stars 1b searches); sinusoid injections >= 50% recovered at semi-amplitude
  >= 0.05 mag and period 0.05-20 d (>= 200 injections, >= 100 processed); DR4 VARIABLE stars of ZTF-visible classes
  >= 50% (>= 100 processed). Reason: same detector as channel 1 (sealed FPR 0.23%, recall 63%), so the gate asks only that
  it behaves comparably on the new population. Cost: a 0.5% ceiling allows about twice channel 1's false-alarm rate.
- 13 Dec 2026, channel 1b targets: every DR4 star with a vari_summary row and flag not VARIABLE (RUWE < 1.4), the exact
  complement of channel 1's targets. Reason: no gap and no double work between 1 and 1b. Cost: none.
- 13 Dec 2026, lunar rule (deviation 2) checked against Deepnil's re-sent text: it matches every point, so no third
  deviation was logged.
