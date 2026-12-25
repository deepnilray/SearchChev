# Pilot gates (written 2026-12-25 before any pilot code ran)

Read-only pilots of four discovery routes. Public outputs are aggregate metrics only; no candidate IDs or positions are published. Each gate is fixed here before the run.

## A. Gaia DR4 novelty detection (gaiadr4.vari_unsupervised)
Sample: 20 source_id windows spread over the full range (about 0.3-1M sources). Score: isolation forest and 20-NN distance on the 18 latent coordinates, per model (VADE_BRIGHT, VADE_FAINT), averaged rank. Labels: DR4 supervised best class from the classifier table, for evaluation only.
- Rare classes: classes making up < 0.5% of the labelled sample.
- PASS if the rare-class share in the top 1% by score is >= 3x their share in the sample, AND the 95th percentile of the same statistic over 200 label shuffles is < 1.5x, AND at least 10 rare-class sources fall in the top 1% (otherwise underpowered).
- Also reported: class mix of the top 1%, share with no supervised class.

## B. UV variables (HEASARC xmmomsuss)
Sample: all detections in 5 boxes (Lockman Hole, CDF-S, COSMOS, XMM-LSS, Orion) for sources with n_obsid >= 3. Statistic: reduced chi-square of per-observation fluxes per filter, with a fractional systematic floor set so the median chi-square p-value is 0.5.
- Filters whose noise floor cannot be calibrated are excluded from the gate. Reported, not gated: flagged fraction among sources with S/N < 5.
- Injection: 2% of eligible sources get a 0.3 mag change in one random epoch. PASS if >= 70% of injected sources with S/N > 10 are flagged at p < 0.001, AND the false-flag rate on uninjected sources whose epochs are replaced by noise draws is < 0.5%.
- Science check (reported, not a gate): flagged fraction among Milliquas AGN vs the rest.

## C. JWST FGS guide stars (MAST Mast.Jwst.Filtered.GuideStar)
- Access: report restricted share of guide-star files over up to 25 programs.
- Photometry: up to 8 public GS-FG files (cap 2 GB). 1-minute binned light curves; report 10-minute precision.
- PASS if the median 10-minute precision is <= 1000 ppm AND an injected 1%-deep, 1-hour box dip is recovered by a 1-hour box search at S/N >= 7 and the right time in >= 80% of injections into light curves longer than 3 h.

## D. Uranus Trojans in ZTF (IRSA IBE)
Known-orbit stacks of the two known Uranus Trojans (2011 QF99, 2014 YX49) using JPL Horizons ephemerides and ZTF science-image cutouts, one season each.
- PASS if 2014 YX49 is detected at S/N >= 5 in its stack AND an off-source control stack (ephemeris shifted by 3 days) gives |S/N| < 3. Reported: S/N of 2011 QF99, single-image and stacked depth versus number of images, used to judge whether a blind L5 search can reach H ~ 10.5.
