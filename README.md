# Fast X-Ray Transients Hiding in eRO-ExTra and Blank Sky: Full-Hemisphere eROSITA-DE DR1+DR2 Data & Code Release

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25383302.svg)](https://doi.org/10.5281/zenodo.25383302)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

This repository and its permanent [Zenodo archive (`10.5281/zenodo.25383302`)](https://doi.org/10.5281/zenodo.25383302) accompany the Research Note:

> **R. Charriez (2026)**, *"Fast X-Ray Transients Hiding in eRO-ExTra and Blank Sky: A Blind Full-Hemisphere 4-Hour Search of eROSITA-DE DR1+DR2"*

![Full-Hemisphere eROSITA-DE FXT Discovery Gallery](paper/fig1_discovery_gallery.png)

## Overview
We performed a blind, exact-Poisson 4-hour cadence (`eROday`) transient search across **1,388 high-latitude (`|b| >= 25°`, non-LMC/SMC) SRG/eROSITA-DE DR1 sky tiles** (`17,988.5 deg²`, `43.6%` of the full sky, `174,654,094` clean `0.2–5.0 keV` photons), cross-matched against **ESA Gaia DR3**, **DESI Legacy DR10** (all nearby Tractor bricks + `10.1-photo-z`), **ESO VHS DR5**, **CatWISE2020**, **Fermi GBM**, **VizieR `J/A+A/693/A62` (*eRO-ExTra*)**, **Freund et al. (2024, `J/A+A/682/A35`)**, and **eROSITA-DE DR2 (`eRASS:3`)**.

### Key Results
1. **Four Blind Published Benchmarks Recovered:** `eRO-QPE1` (#1), `SRGt J123822.3-253206` (#2), `1eRASS J153406.2-090332`, and `1eRASS J030522.6-062334` (`AT 2019bgz` / `ZTF19aafpyse`).
2. **Three *eRO-ExTra* Transients Reclassified as `< 4–16 hr` FXTs:**
   - `1eRASS J051351.1-322908` (*eRO-ExTra* #112): `48/49` cts in `33.5 s`, `0` cts `< 0.5 keV` (`>6σ` vs coronal flares), `F_X,pk = 1.62e-12`, `DR1/DR2 = 2.59×`, `z_phot = 1.085`.
   - `1eRASS J025830.7-182224` (*eRO-ExTra* #33): multi-pass decay `0->7->27->14->2`, `~4.5σ` absorbed hard spectrum, `F_X,pk = 1.01e-12`, `DR1/DR2 = 2.62×`, `REX` host `z_phot = 0.308`.
   - `1eRASS J230453.8-393631` (*eRO-ExTra* #292): `0->14->72->0` in `~8 hr`, `F_X,pk = 3.81e-12`, `DR1/DR2 = 2.57×`, `3.14"` (`~9.4 kpc`) off-nucleus on blue star-forming galaxy (`z_phot = 0.176`).
3. **Two Uncataloged Optically Dark (`r > 24.5`) Blank-Sky Single-Pass FXTs:**
   - `1eRASS J142049.3-263739` (`26/26` cts in `36.3 s`, `DR1/DR2 = 2.98×`) and `1eRASS J123811.3-095710` (`24/24` cts in `34.2 s`, `DR1/DR2 = 2.48×`), absent from *eRO-ExTra*, Freund+2024, and NED, with completely blank `90%` circles across Legacy DR10, ESO VHS, and CatWISE2020.
4. **All-Sky FXT Rate (`17,988.5 deg²`, `73.8 deg² yr`):** `3,353 (+2,003/-1,330) sky^-1 yr^-1` (`T_dur = 4 hr`) to `13,302 (+7,944/-5,275) sky^-1 yr^-1` (`T_dur = 1 hr`) at `F_X,lim ~ 10^-12 erg s^-1 cm^-2`.

## Contents of This Release
- `paper/rnaas_strict.tex` + `references.bib` + `fig1_discovery_gallery.png`: Strict RNAAS-compliant LaTeX submission.
- `paper/main_extended.tex` + `manuscript_erosita_fxt_tde.md` + `fig2_phase_space_and_rate.png`: Extended manuscript with full summary tables and phase-space/rate analysis.
- `paper/swift_too_and_atel_draft.md`: ATel & follow-up proposal drafts (including `ESO 118-37`).
- `data/fxt_physics_bundle.json`: Exact photon-level audits, `eROday` light curves, luminosities, and sky-rate calculations.
- `data/referee_audit_report.json`: Full SDSS DR17, ZTF/ALeRCE, and NED verification logs.
- `data/erosita_final_survivors_300.csv` & `data/erosita_final_survivors_full.csv`: Complete vetted non-QSO, non-stellar survivor tables.
- `code/`: Reproducible Python 3.12 scanner (`erosita_scan.py`), Gaia/DR2 vetter (`erosita_vet.py`), forensic dossier builders (`erosita_dossier.py`, `forensics_j051351.py`, `forensics_full_hemisphere.py`), DR2 SCS query (`check_dr2_erass3.py`), physics/rate calculator (`fxt_physics_and_rates.py`), and figure generator (`make_paper_figures.py`).

## Reproducing the Figures & Rates
```bash
python -m venv .venv && source .venv/bin/activate
pip install numpy scipy astropy matplotlib pillow
python code/make_paper_figures.py
```

## License
- Code: MIT License
- Data, Figures & Text: CC-BY 4.0 International
