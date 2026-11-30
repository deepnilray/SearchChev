# Changes from v1 to v1.1

* Catalogue grew from 5,778 to 6,843 grade A/B stars (A 3,669, B 3,174): the 5,778 v1 stars plus 1,065 further stars (batch v2).
* New variable stars grew from 32 to 38 (six added from batch v2, among them one detached eclipsing binary).
* Refinement 1: a match to the Arevalo et al. (2026) ZTF machine-learning catalogue counts as known only when its class is a variable-star class.
* Refinement 2: vetting now reads light curves from all three partition orders (4, 5, 6).
* New file `new_variables_v2.csv` with variable type and ZVAR period recovery; periods equal those in the paper's table.
* New `selection_function/` folder (binned fraction of periodic variables with a published Gaia DR3 variability result, rerun summary, denominator tiles).
* New `code/` folder with the analysis and vetting scripts.
* Single catalogue file `catalogue_v2.csv` with a harmonised column set replaces `catalogue_v1.csv`; v1 counts (5,778 stars, 32 new) are superseded by this version.
* Paper: preprint v2 (searchchev_v2.pdf) describes these numbers.
