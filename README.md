# SearchChev

**An open, pre-registered audit of the variable stars that Gaia misses.**

[![Catalogue DOI](https://img.shields.io/badge/catalogue%20v2-10.5281%2Fzenodo.24867256-blue)](https://doi.org/10.5281/zenodo.24867256)
[![Preprint](https://img.shields.io/badge/preprint-10.20944%2Fpreprints202611.3056-orange)](https://doi.org/10.20944/preprints202611.3056.v1)
[![Rubin pre-registration](https://img.shields.io/badge/Rubin%20pre--registration-10.5281%2Fzenodo.25149163-purple)](https://doi.org/10.5281/zenodo.25149163)
[![Licence: MIT](https://img.shields.io/badge/licence-MIT-green)](LICENSE)

Gaia, ESA's billion-star mission, tells astronomers which stars vary in brightness, and most of the field treats that
label as complete. SearchChev tests the claim against an independent survey. It reads Zwicky Transient Facility (ZTF)
light curves for Gaia stars that Gaia left unlabelled, finds the periodic ones with a detector frozen before the search,
and measures how much of the variable sky the Gaia label actually covers.

**Author and maintainer:** Deepnil Ray ([ORCID 0000-0001-8779-0700](https://orcid.org/0000-0001-8779-0700)),
Ashoka University and The NoRCEL Institute.

## Results so far

| | |
|---|---|
| Gaia DR3 stars with no variability result, in the search footprint | **40.4 million** |
| Stars with an isolated ZTF light curve, scored by the frozen detector | **13.9 million** |
| Periodic variables recovered (grade A and B) | **6,843** |
| Variables in no catalogue before Gaia DR4 | **38**, including 4 detached eclipsing binaries |
| ZTF-detectable periodic variables that Gaia DR3 gave a variability result | **77%** (75–78%) |
| Predictions deposited before Gaia DR4 that passed | **4 of 5** (the trend test failed, and is reported) |
| Detector performance on sealed sky tiles | AUC **0.954** (0.939 lower bound; shuffled-label control 0.494) |

Of the 38 new variables, ZVAR's automated periodograms recover 27 periods. The other 11 were found by SearchChev alone.
The paper describing these results is under review at *New Astronomy*.

## Why it matters

Variable stars measure distances across the Galaxy and beyond, weigh stars in binaries, and date stellar populations.
Surveys and machine-learning classifiers train on Gaia's variability label. If a quarter of detectable periodic
variables are missing from it, every study built on that label inherits the gap, unevenly in period, amplitude and
brightness. SearchChev measures that gap directly, so it can be corrected for, and publishes the stars that fill it.

## How it guards against fooling itself

The project follows a written protocol ([`QUALITY.md`](https://github.com/deepnilray/SearchChev/blob/dr4-engine/QUALITY.md)) built so a result
cannot be tuned after the fact.

1. **Frozen before searching.** Detector thresholds are fixed on training data, then scored once on sky tiles sealed
   beforehand. Each search freezes its code with a SHA-256 hash in a `FROZEN.md` file. Any later change is logged as a
   deviation.
2. **Pre-registered.** Predictions are deposited on Zenodo before the data arrive, then scored. This was done for
   Gaia DR4 on 2 December 2026, and for the Rubin Observatory alert stream for its window from December 2026 to February 2027.
3. **Measured detection limits.** Synthetic signals are injected into real light curves, so every channel states what
   it can and cannot find.
4. **Quality gates.** A search runs at scale only after its pilot passes preset gates for false-alarm rate, injection
   recovery and recovery of known variables. Two DR4 channels failed their gates on 12 December 2026 and were
   redesigned, not run.
5. **Prior-art check.** Every candidate is checked against VSX, SIMBAD, VizieR, ALeRCE, SCoPe, SNAD, ZVAR and more.
   A failed lookup gives `UNVERIFIED`, never `NEW`.
6. **Independent review.** New code is checked by a separate reviewer before it runs.
7. **Known artefacts removed.** These include 1-day aliases of the lunar month, Gaia scanning-law periods and blended
   neighbours.

## Current work: what Gaia DR4 still misses

Gaia DR4 (December 2026) flags far more stars as variable. Its flag catches 99.6% of known variables, but it also flags
about a quarter of constant control stars. SearchChev is now running a multi-channel search of DR4 for variables it still
leaves unflagged. The channels cover periodic, eclipsing, aperiodic, very short and very long periods, X-ray-selected,
southern-sky (Gaia epoch photometry alone), colour-only and century-scale variables. The coverage map, each channel's
detection limits and its status are kept in
[`EXHAUSTIVE.md`](https://github.com/deepnilray/SearchChev/blob/dr4-engine/EXHAUSTIVE.md).

All searches run on GitHub Actions. They shard the sky into thousands of tiles, restart themselves when a job hits its
time limit, and commit each tile's output to a results branch.

## Data and privacy

Code, gates, injection tests and summary statistics are public. Lists of unconfirmed candidates are encrypted with
[age](https://age-encryption.org) (`seal.py`) until they are checked and published, so discoveries are reported by
the people who made them. Released catalogues live on Zenodo.

## Repository map

```
main                  this page, the licence and the workflow definitions
dr4-engine            current code: search engine, prior-art checker, paper, selection function,
                      DR4 prediction and scoring, EXHAUSTIVE.md and QUALITY.md
realsky-validation    the original DR3 search code (realsky.py, vet.py)
realsky-results       DR3 search output, partition by partition
*-results             output of each DR4 channel (dr4bulk, xray, dasch, exhaustive, century, sf-dr4)
rubin-prereg          the frozen Rubin alert pre-registration
```

`varwise_gaia_hunt.py` and `eulerattack.py` on this branch are earlier experiments that cross-match the VarWISE
infrared variable catalogue with optical surveys.

## Data products

| Product | DOI |
|---|---|
| SearchChev catalogue v2 (6,843 variables) | [10.5281/zenodo.24867256](https://doi.org/10.5281/zenodo.24867256) |
| Catalogue v1 and sealed Gaia DR4 prediction | [10.5281/zenodo.24579691](https://doi.org/10.5281/zenodo.24579691) |
| Rubin alert-completeness pre-registration | [10.5281/zenodo.25149163](https://doi.org/10.5281/zenodo.25149163) |
| Preprint | [10.20944/preprints202611.3056.v1](https://doi.org/10.20944/preprints202611.3056.v1) |

## Citing

If you use SearchChev or its catalogue, please cite the catalogue DOI above. Citation metadata is in
[`CITATION.cff`](CITATION.cff).

## Licence

Code: [MIT](LICENSE). Catalogues and pre-registrations carry the licences given on their Zenodo records.
