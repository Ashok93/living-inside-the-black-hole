# Living Inside the Black Hole: The Weight, the Warmth and the Flush

Code and data for the paper of the same title ([paper/main.pdf](paper/main.pdf); preprint on Zenodo,
[doi:10.5281/zenodo.25328134](https://doi.org/10.5281/zenodo.25328134); not peer reviewed).

The paper takes one premise: our universe lives inside the largest black hole a universe with dark energy can hold (the
Nariai hole), at full size now. With no fitted parameter it derives:
- the galaxy acceleration, a0 = c² √Λ / 2π = 1.493 × 10⁻¹⁰ m s⁻²;
- the dark-matter-to-dark-energy ratio, Ω_c/Ω_DE = 2/(3√3) = 0.3849;
- the ordinary-matter share, Ω_ord/Ω_c = 1/(3√3) = 0.19245;
- with flat space, the whole cosmic pie, Ω_DE : Ω_c : Ω_ord = 27 : 6√3 : 2 = 0.6854 : 0.2638 : 0.0508;
- with the measured baryons, a neutrino-mass sum of about 0.06 eV in normal ordering;
- from the dark-energy history, a0 over time, with a0(1)/a0(0) = 2.61.

This repository reproduces the numbers, tables and figures computed in the paper.

## Requirements

- [uv](https://docs.astral.sh/uv/). uv installs Python 3.12 and the pinned packages (numpy, scipy, sympy, matplotlib) from
  `uv.lock`.
- Optional: [tectonic](https://tectonic-typesetting.github.io/) to rebuild the PDF.

## Reproduce

```sh
uv sync
uv run python scripts/run_all.py
cd paper && tectonic main.tex      # optional: rebuild paper/main.pdf
```

`run_all.py` runs 12 scripts single-threaded in about 15 s on a laptop. For each script it prints one line: the exit code, the
wall time and a key output line. Outputs go to:
- `outputs/<script>_out.txt`, one file per script;
- `outputs/runtimes.tsv`, the wall times;
- `paper/figs/*.pdf`, rewritten by `make_figures.py`.

The committed `outputs/` hold the expected results. After a run, `git diff outputs/` should show only timing lines
(`[... s]`, `time ... s`).

`outputs/cmb_bao_check_out.txt` (Sec. 9.1) is shipped, not regenerated. It needs the Planck 2018 likelihoods and CAMB, and
was computed with the likelihood code of the dark-energy paper (doi:10.5281/zenodo.25099331).

## Where each number comes from

| paper quantity | script | output (`outputs/`) |
|---|---|---|
| Nariai limit, temperatures 1.000545 / 0.999456, hole family (Sec. 3, Table 1, Fig. 2) | `nariai_checks.py`, `galaxy_law_checks.py`, `make_figures.py` | `nariai_checks_out.txt` §1, §5; `galaxy_law_checks_out.txt` |
| galaxy law: limits, Bose–Einstein form (Sec. 4, Appendix A) | `galaxy_law_checks.py` | `galaxy_law_checks_out.txt` |
| BTFR from the baryons alone: slope 3.74–3.82, scatter (Sec. 4) | `btfr_headline.py` (with `btfr_predict.py`, `btfr_compare.py`) | `btfr_headline_out.txt` |
| radial acceleration relation (Fig. 3) | `make_figures.py` | `make_figures_out.txt` |
| a0 = 1.493, T_N, period, empty de Sitter (Sec. 5, Table 2) | `headline_numbers.py` | `headline_numbers_out.txt` lines 4–5 |
| simple cosmological forms of a0 (Table 4) | `nariai_checks.py` | `nariai_checks_out.txt` §7 |
| comparison with the calibrated SPARC fits (Sec. 5.2) | `headline_numbers.py` | `headline_numbers_out.txt`, last block |
| Ω_c/Ω_DE = 2/(3√3): pulls, masses, radii, epoch, look-elsewhere (Sec. 6) | `nariai_checks.py`, `headline_numbers.py` | `nariai_checks_out.txt` §8; `headline_numbers_out.txt` |
| predicted Ω_m against DESI DR2 (Table 5, Fig. 4) | `weight_vs_desi.py`, `make_figures.py` | `weight_vs_desi_out.txt` |
| the flush: 1/(3√3), the pie, Ω_m, Ω_c² = 2 Ω_ord Ω_Λ (Secs. 8.1–8.2) | `flush_bookkeeping_check.py` | `flush_bookkeeping_check_out.txt` |
| the flush against the data (Table 6), chance counts (Sec. 8.5), Verlinde (Sec. 13) | `ordinary_matter_check.py` | `ordinary_matter_check_out.txt` §2–7 |
| neutrinos and baryons (Sec. 8.4, Table 7) | `neutrinos_from_flush.py` | `neutrinos_from_flush_out.txt` |
| the feeding parent, a0 over time, MUSE-DARK III, RC41/CRISTAL, Milgrom 2017, the blind ratios 1.88 / 1.65 (Secs. 7, 9.2; Table 8; Fig. 5) | `parent_feeding_time_check.py`, `make_figures.py` | `parent_feeding_time_check_out.txt` |
| a0 ∝ H(z) comparison, 1.79 / 1.61 (Table 8) | `muse_a0z_compare.py`, `headline_numbers.py` | `muse_a0z_compare_out.txt` line 1 |
| dark energy must fade: m0 ≥ 0.970 / 0.936 (Sec. 9.3) | `parent_asymptotic_check.py` | `parent_asymptotic_check_out.txt` §3 |
| CMB and BAO: Δχ² = −4.63, σ8 = 0.796 (Sec. 9.1) | (shipped) | `cmb_bao_check_out.txt` |

Not regenerated here:
- the rows of Table 9 (tests of the galaxy law against SPARC, LITTLE THINGS, Gaia, KiDS and other data) are results of earlier
  analyses and are quoted in the paper;
- the calibrated SPARC fits used in Sec. 5.2 are given in `data/sparc_protocol_fits.txt`.

## Data

Every input file the scripts read is in `data/`; see [data/README.md](data/README.md) for sources, citations and retrieval
dates. Published numbers are hard-coded in the scripts, each with its citation in the script's docstring:
- Planck 2018 VI, A&A 641, A6 (2020): Table 2, eq. 12;
- DESI DR2, Phys. Rev. D 112, 083515 (2025): Table 5, eq. 14;
- MUSE-DARK III, Ciocan et al., A&A 709, L16 (2026);
- NuFIT 5.0, Esteban et al., JHEP 09 (2020) 178;
- RC41, Genzel et al., ApJ 902, 98 (2020); CRISTAL, Lee et al. (2025);
- Genzel et al., Nature 543, 397 (2017); Milgrom, arXiv:1703.06110 (2017);
- McGaugh, Lelli & Schombert, PRL 117, 201101 (2016);
- the ω_b–ω_c correlation of the Planck 2018 chains, from the CosmoMC covariance files (Lewis & Bridle, PRD 66, 103511, 2002).

## How to cite

A. Muralidharan, *Living Inside the Black Hole: The Weight, the Warmth and the Flush*, preprint v1.0 (2026),
[doi:10.5281/zenodo.25328134](https://doi.org/10.5281/zenodo.25328134).

## Licence

- Code (`scripts/`, `pyproject.toml`): MIT, see [LICENSE](LICENSE).
- Paper (`paper/`: LaTeX sources, figures and PDF): CC BY 4.0, see [paper/LICENSE](paper/LICENSE).
- Data in `data/sparc/` are from the SPARC database (Lelli, McGaugh & Schombert); please cite the original papers listed in
  [data/README.md](data/README.md).
