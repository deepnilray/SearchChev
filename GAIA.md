# Gaia DR4 novelty search: gates fixed before the full run (26 Dec 2026)

Data: gaiadr4.vari_unsupervised (101,836,005 rows, 18 latent coordinates; Huijse et al. 2612.03624), joined to
gaiadr4.vari_classifier_result for labels. Anonymous TAP, 50,000-row keyset pages over source_id.

Method: per model (VADE_BRIGHT, VADE_FAINT): drop inactive dimensions, standardise; IsolationForest (300 trees) and
distance to the 20th neighbour in a 300,000-row reference set, both fitted on half of a 60-page sample and calibrated
to percentiles on the other half; score = mean of the two percentiles.

Pilot (25 Dec, 698k rows): rare-class enrichment in the top 1% = 5.69x, shuffled control p95 = 1.22, 265 rare in top.

Gate for the full run (per model, both must pass):
- rare classes (labelled share < 0.5%) are >= 3x over-represented among labelled sources in the top 1%, the
  binomial 95% null band there is < 1.5x, and >= 100 rare sources are in the top 1%;
- the same enrichment is >= 3x in the top 0.1%.
Only if the gate passes do the unlabelled top-scoring sources become candidates for cross-checking (SIMBAD, VSX,
Gaia DR3/DR4 variability tables, literature) before anything is reported. Candidate source_ids are sealed; public
logs and artifacts hold counts and histograms only.

Smoke test (run 51922536345, 26 Dec): 20 x 5,000-row fit pages, 2 shards x 2 pages, merge; ran clean, no duplicate rows, no invalid vectors.
Full run settings: 600 x 5,000-row fit pages, 200,000-row kNN reference, 8 shards.
