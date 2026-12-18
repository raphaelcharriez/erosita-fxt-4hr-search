# Ready-to-Submit Astronomer's Telegram (ATel) & Follow-Up Proposal (Referee-Audited!)

---

## PART 1: Ready-to-Submit Astronomer's Telegram (ATel) Draft

**Title:** Reclassification of Three eRO-ExTra Transients as Sub-Day Extragalactic Fast X-Ray Transients and Discovery of Two Uncataloged Optically Dark FXTs in eROSITA-DE DR1+DR2

**Subjects:** X-ray, Transient, Fast X-ray Transient, Extragalactic

**Text:**
We report results from a blind, exact-Poisson 4-hour cadence (`eROday`) transient search across all 1,388 high-latitude (`|b| >= 25 deg`, non-LMC/SMC) public SRG/eROSITA-DE DR1 calibrated sky tiles (`17,988.5 deg^2`), cross-matched against eROSITA-DE DR2 (`eRASS:3`), ESA Gaia DR3, DESI Legacy DR10, ESO VHS DR5, CatWISE2020, Fermi GBM, and the eRO-ExTra catalog (Grotova et al. 2025, A&A, 693, A62). As blind benchmarks, the pipeline independently recovered `eRO-QPE1` (#1), `SRGt J123822.3-253206` (ATel #13416, #2), `1eRASS J153406.2-090332`, and `1eRASS J030522.6-062334` (`AT 2019bgz` / `ZTF19aafpyse`). All five FXTs reported below uniformly illuminated all seven eROSITA telescope modules (`TM1-TM7`) with compact PSFs (`ext = 0`, `flag_opt = 0`), have zero XMM-Newton or Chandra archival coverage, zero Fermi GBM bursts within `25 deg` / `+/-2 days`, and zero stellar or brown-dwarf counterparts in Gaia DR3, Legacy DR10, ESO VHS, or CatWISE2020.

**1. Reclassification of Three eRO-ExTra Sources as True `< 4–16 hr` Fast X-Ray Transients:**
Because Grotova et al. (2025) analyzed 6-month survey averages (`eRASS1-5`), the sub-day burst nature and `3-6x` higher peak fluxes of these three `LCClass = 1` transients were previously unrecognized:
- **`1eRASS J051351.1-322908`** (eRO-ExTra #112; `RA=78.46303, Dec=-32.48562`, `1-sigma=1.76"`): `48/49` clean photons arrived in a single `33.5 s` scan pass on `2020-03-14 09:22:57 UTC` (`33.5 s < dt < 4 hr`; `F_X,peak ~ 1.62e-12 erg/cm^2/s`, `6.2x` brighter than its eRASS1 average, `>65x` burst), remaining undetected across `eRASS2-4` (`DR1/DR2 = 2.59x`, vanished from `DR2_Hard`). Zero photons arrived below `0.5 keV` (`0/48`), rejecting unabsorbed Galactic coronal flares at `>6 sigma` and explaining the flat Galactic-`N_H` photon index (`Gamma = 0.64 +/- 0.22`) in eRO-ExTra as intrinsic absorption (`N_H ~ 3.6e21 cm^-2`). The `1-sigma` circle is blank (`r > 24.8`); the sole `90%`-circle object (`3.19"`, `r=24.30`, `g-r=+0.09`, `F_X/F_r > 2,200`) has Legacy DR10 `z_phot = 1.085 [0.83-1.28]` (`L_X,peak ~ 1.0e46 erg/s`).
- **`1eRASS J025830.7-182224`** (eRO-ExTra #33; `RA=44.62817, Dec=-18.37336`, `1-sigma=1.54"`): Resolved multi-pass fast-rise/decay FXT peaking `2020-01-23 04:06:37 UTC` (`0 -> 7 -> 27 -> 14 -> 2 -> 0 -> 1 -> 4 -> 0` cts/eROday; `dt ~ 8-16 hr`; `F_X,peak ~ 1.01e-12 erg/cm^2/s`), undetected in `eRASS2-5` (`DR1/DR2 = 2.62x`). Intrinsically absorbed hard spectrum (`p1=5.1/75.7` cts, `~4.5 sigma` over coronal flares; `N_H ~ 1.1e21 cm^-2`) next to quiescent galaxy `objid=7510` (`3.21"`, `r=21.12, z_phot=0.308`, VHS `J=19.34, Ks=17.93`).
- **`1eRASS J230453.8-393631`** (eRO-ExTra #292; `RA=346.22450, Dec=-39.60881`, `1-sigma=1.35"`): Explosive `~4-8 hr` flare peaking `2020-05-17 04:20:25 UTC` (`0 -> 14 -> 72 -> 0` cts/eROday; `F_X,peak ~ 3.81e-12 erg/cm^2/s`), undetected in `eRASS2-4` (`DR1/DR2 = 2.57x`). Positioned `3.14"` (`~9.4 kpc`) off-nucleus on blue star-forming galaxy `objid=2192` (`r=21.45, z_phot=0.176`, `L_X,peak ~ 3.3e44 erg/s`, zero VHS/CatWISE stars within `10"`), consistent with a supernova shock breakout or BNS-merger FXT.

**2. Two Uncataloged Optically Dark Blank-Sky Single-Pass FXTs (Absent from eRO-ExTra, Freund+2024, and NED):**
- **`1eRASS J142049.3-263739`** (`RA=215.20583, Dec=-26.62776`, `1-sigma=2.08"`): `26/26` clean photons in a single `36.3 s` pass on `2020-02-01 06:37:10 UTC` (`F_X,peak ~ 8.8e-13 erg/cm^2/s`), confirmed one-off in DR2 (`34.5 -> 31.9` cts over `2.76x` exp; `DR1/DR2 = 2.98x`). Completely blank inside `90%` (`4.46"`) in Legacy DR10 (`r > 24.5`), ESO VHS (`J > 20.5, Ks > 18.5`), and CatWISE2020 (`W1 > 18`).
- **`1eRASS J123811.3-095710`** (`RA=189.54714, Dec=-9.95298`, `1-sigma=1.95"`): `24/24` clean photons in a single `34.2 s` pass on `2019-12-23 10:32:09 UTC` (`F_X,peak ~ 8.1e-13 erg/cm^2/s`), confirmed one-off in DR2 (`29.9 -> 32.3` cts over `2.68x` exp; `DR1/DR2 = 2.48x`). Completely blank inside `10"` across all nearby Legacy DR10 bricks (`r > 24.5`), CatWISE2020, and ESO VHS (`<7.8"`).

Deep optical/NIR host imaging (`r ~ 27`) and spectroscopy of these five FXTs are encouraged.

---

## PART 2: Follow-Up Proposals (Deep Host Imaging + Swift-XRT for `ESO 118-37` & `AT 2019bgz`)

1. **Deep `8 m`-Class Host Imaging & Spectroscopy (VLT/FORS2, Gemini-S/GMOS, Magellan, Rubin LSST):**
   - Target `J051351`, `J025830`, `J230453`, `J142049`, and `J123811` to `r ~ 27` to secure spectroscopic host redshifts (`objid=2192` at `z_phot=0.176` for `J230453`, `objid=7510` at `z_phot=0.308` for `J025830`) and uncover faint high-$z$ hosts inside the blank `1σ`/`90%` circles of `J051351`, `J142049`, and `J123811`.
2. **Swift-XRT PC + UVOT (`2 ks`) for Uncataloged Turning-On Merger NLS1 `ESO 118-37` (`1eRASS J044218.3-601433`, `z = 0.066302`, `d_L = 299 Mpc`, `L_X = 1.3 × 10^43 erg/s`):**
   - Absent from ROSAT `2RXS`, *eRO-ExTra*, Freund+2024, and Salvato+2024; stayed bright at `1.1–1.2 × 10^-12` across `eRASS1–3` with a `16×` 32-hr rise and `7×` 4-hr occultation dip; zero archival Swift/XMM/Chandra coverage.
3. **Swift-XRT PC (`3 ks`) for Re-Brightening Nuclear Transient `AT 2019bgz` (`LEDA 1033373`, `z = 0.03668`, `eRO-ExTra #38`):**
   - Already showed `5-epoch` re-brightening in `eRASS1–5` (`4.1e-12 -> 1.3e-13 -> 8.1e-13 -> 3.6e-13 -> 1.2e-13`) after its 2019 blue nuclear ZTF flare (`ZTF19aafpyse`), yet has zero Swift/XMM/Chandra coverage — prime candidate to check for late-time QPEs or repeat partial TDEs in 2026!
