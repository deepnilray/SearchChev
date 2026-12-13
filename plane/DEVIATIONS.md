# Channel 2 (plane): deviations from the frozen channel 1 detector

The detector, model and threshold are channel 1's (results/realsky1/model, loaded and checked by exhaustive/ch01b.py),
including deviation 2 (lunar windows). Every change for the plane is listed here; plane/FROZEN.md, written after the
pilot passes, carries this list with the hash.

- D1. Isolation cut removed; replaced by the contamination test (plane.py, `contamination`): Gaia DR4 sources within 5"
  (ZTF PSF FWHM 2.5"), predicted ZTF r and g flux shares, DR4 epoch photometry and ZTF light curves of every neighbour
  that could explain the signal. BLEND_DR4 and BLEND_ZTF are rejected; CLEAN, CONTAM_POSSIBLE and CONTAM_UNVERIFIED go on
  to prior-art with their label.
- D2. Targets: DR4 stars G 13-18.5 not flagged VARIABLE, owning a ZTF object (brightest predicted r x PSF weight within
  1.5"), RUWE < 1.4, |b| < 15 deg, dec >= -25 deg. Constants: the NON_VARIABLE subset.
- D3. Partition edges: the pilot leaves out stars within 7" of the partition edge; the full run reads Gaia and ZTF in a
  7" margin around each partition so no star is left out.
