# Data

| file | content | source and citation | retrieved |
|---|---|---|---|
| `sparc/SPARC_Lelli2016c.mrt` | SPARC Table 1: galaxy properties (distance, inclination, luminosity, HI mass, quality flag) | Lelli, McGaugh & Schombert, *SPARC: mass models for 175 disk galaxies with Spitzer photometry and accurate rotation curves*, AJ 152, 157 (2016); SPARC database, https://astroweb.case.edu/SPARC/ | 2026-12-11 |
| `sparc/MassModels_Lelli2016c.mrt` | SPARC mass models: rotation curves with gas, disk and bulge contributions | Lelli, McGaugh & Schombert, AJ 152, 157 (2016); SPARC database | 2026-12-11 |
| `sparc/BTFR_Lelli2019.mrt` | baryonic masses and flat velocities | Lelli, McGaugh, Schombert, Desmond & Katz, MNRAS 484, 3267 (2019); SPARC database | 2026-12-11 |
| `sparc/RAR.mrt` | radial acceleration relation, 2693 points (data behind Fig. 2) | Lelli, McGaugh, Schombert & Pawlowski, ApJ 836, 152 (2017); SPARC database | 2026-12-11 |
| `sparc_protocol_fits.txt` | 24 best fits of a0 with the calibrated SPARC protocol (per-galaxy nuisances), with their error budgets | earlier analysis of the SPARC data above; not regenerated in this package | 2026-12-14 |
| `a0z_full_size_parent.csv` | a0(z)/a0(0) for a parent held at full size at all times (columns: z, constant Λ, our dark-energy law) | earlier reading of the mass history, computed from the dark-energy law of the companion paper (doi:10.5281/zenodo.25099331); not regenerated in this package | 2026-12-13 |

How the files are used:
- `sparc/*.mrt` are read by `scripts/btfr_predict.py`, `scripts/btfr_compare.py` (through `scripts/btfr_headline.py`) and by
  `scripts/make_figures.py` (Fig. 3).
- `sparc_protocol_fits.txt` is read by `scripts/headline_numbers.py` (Sec. 5.2).
- `a0z_full_size_parent.csv` is read by `scripts/muse_a0z_compare.py`. Its value at z = 1, 1.153, is the "at most about 15%" of
  Sec. 9.2.

All other inputs are published numbers, hard-coded in the scripts with their citations.
