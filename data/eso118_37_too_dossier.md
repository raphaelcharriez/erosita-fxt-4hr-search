# Follow-Up Dossier: 1eRASS J044218.3-601433 (ESO 118-37 / PGC 15852)

## Executive Summary
An exact-Poisson blind 4-hour cadence search of public **eROSITA-DE DR1** calibrated event lists (`tile 066_150`, `em01_066150_020_EventList_c010.fits.gz`) independently flagged **1eRASS J044218.3-601433** as a bright, ultra-soft (`medE = 0.67 keV`, `69% < 0.8 keV`), rapidly variable nuclear X-ray source in the unstudied interacting spiral galaxy **ESO 118-37 (PGC 15852)**.

It exhibits an exposure-verified **16× intrinsic rise** over 32 hours (`2020-01-09` to `2020-01-11 UTC`) followed by a sharp **7× 4-hour dip and rebound** (`eROdays 155–157`), was **undetected in ROSAT 2RXS**, has **never been observed by Swift-XRT, XMM-Newton, or Chandra**, is **radio-quiet** in SUMSS, has **no published optical spectrum (absent from 6dFGS)**, and is **not listed as an AGN in SIMBAD or MilliQuas**.

---

## Key Measured Parameters
| Property | Measurement | Source |
| :--- | :--- | :--- |
| **X-ray Name** | `1eRASS J044218.3-601433` | eROSITA-DE DR1 (`erass1main`) |
| **X-ray Position (J2000)** | `RA = 70.57658°`, `Dec = -60.24251°` (`04h 42m 18.38s`, `-60° 14' 33.0"`) | eRASS1 (`1σ err = 0.97"`) |
| **Host Galaxy** | `ESO 118-37` (`PGC 15852`, interacting blue merger, `type = DEV`, `R_eff = 10.35"`) | DESI Legacy DR10 (`0704m602`) |
| **Nuclear Offset** | **`0.78"`** (Gaia DR3 `4677802749278640896`, `plx_snr = -1.04`, `pm = 0.45 mas/yr`), **`0.83"`** (Legacy DR10), **`0.72"`** (ESO VHS `Pgal = 0.993`) | Multi-wavelength astrometry |
| **0.2–2.3 keV Mean Flux (`b1`)** | `1.22 × 10^-12 erg cm^-2 s^-1` (`p1 [0.2–0.5] = 5.05e-13`, `p2 [0.5–1.0] = 4.41e-13`, `p3 [1.0–2.0] = 2.17e-13`) | eRASS1 |
| **Photon Statistics (30" ap)** | `388` clean `TM1–TM7` photons across 48 active eROdays (`r_med = 9.9"`, `ann_bg = 0.09`, all 7 cameras uniform) | Tile `066_150` event list |
| **Intrinsic Variability** | **16× rise** (`Rel_rate = 2.4 -> 38.3`, `eROdays 145 -> 153`) + **7× 4-hr dip/rebound** (`32.9 -> 4.8 -> 27.2`, `eROdays 155 -> 157`) against steady local patch bg (`79–139` cts) | Exposure-normalized eROday LC |
| **Optical / NIR / MIR** | `g = 15.78, r = 15.25, i = 15.00, z = 14.87` (Legacy DR10); `J = 15.84, Ks = 14.45` (ESO VHS); `W1 = 12.73, W2 = 12.14, W3 = 8.69, W4 = 6.50` (`W1 - W2 = +0.595`, AllWISE) | Legacy DR10 / VHS / AllWISE |
| **Prior X-ray & Radio History** | **ROSAT 2RXS: NONE** (`< ~2 × 10^-13`), **Swift / XMM / Chandra: NEVER OBSERVED**, **SUMSS 843 MHz: NONE** (`< 6 mJy`) | HEASARC TAP |

---

## eROSITA-DE DR2 (`eRASS:3`, 1.5-Year Stack) Confirmation!
Querying the newly released **eROSITA-DE DR2 (`3eRASS J044218.4-601433`, `2,242 s` = `2.88×` DR1 exposure)** yields `ml_cts_1 = 2,652.5 ± 53.3` (`det_like_0 = 10,835`, `pos_err = 0.46"`), **`ml_flux_1 = 1.10 × 10^-12 erg cm^-2 s^-1`** (nearly identical to DR1's `1.22 × 10^-12`, with the same ultra-soft SED: `p1 = 4.43e-13, p2 = 4.05e-13, p3 = 1.94e-13, p4 = 1.33e-13`), plus a new `DR2_Hard` detection (`407115000006`).
**Physical Verdict:** This rules out a fast-fading 2020 TDE and confirms **Hypothesis 2** — `ESO 118-37` is a previously uncataloged, persistently luminous, ultra-soft, rapidly dipping **super-Eddington Narrow-Line Seyfert 1 (NLS1) / turning-on merger AGN** (absent in ROSAT `2RXS` 30 years prior, `>6×` brighter in 2020–2021) or an ultra-long-lived (`>1.5 yr`) super-Eddington TDE like `XJ1500+0154`.

## Astrophysical Hypotheses & Decisive Follow-Up Test
1. **Unstudied Tidal Disruption Event (TDE) / Repeating Nuclear Transient (2019–2020):** Explains the ROSAT non-detection, ultra-soft `0.67 keV` spectrum, merger-galaxy host (`W1 - W2 = +0.595` below bright-AGN cut), and rapid variability. **Prediction (2026):** Flux will have faded by `>10–100×` to `< 10^-13 erg cm^-2 s^-1` (or show late-time QPE eruptions).
2. **Unstudied Super-Eddington Narrow-Line Seyfert 1 (NLS1) / Compton-Thick Occultation Dipper:** Merger-triggered low-mass SMBH accreting near Eddington with rapid soft-excess flares and 4-hour absorbing-cloud eclipses (`eROday 156`). **Prediction (2026):** Remains bright at `~0.5–2 × 10^-12 erg cm^-2 s^-1` (`~0.03–0.06 cts/s` in Swift-XRT PC).

### Recommended Observation
- **Swift-XRT PC + UVOT (2 ks snapshot, 1–2 visits):** A `2 ks` PC exposure yields `~60–120` photons if persistent (`~10^-12`) or a decisive `>30×` fading upper limit (`< 3 × 10^-14`) if it was a 2020 TDE, immediately distinguishing a transient TDE from a newly uncovered super-Eddington NLS1!
- **Southern Optical Spectrum (SAAO / SOAR / 2.3m ANU):** Determine host redshift $z$ (thus exact $L_X$), test for narrow Balmer/Fe II (NLS1) vs broad He II/H$\alpha$ or quiescent post-starburst absorption (TDE).

## Supporting Figures
- 4-panel eROSITA-DE DR1 light curve, `E–t`, and 7-telescope coincidence: [E1_ESO118-37.png](file:///Users/raphaelcharriez/Desktop/Workspace/messenger-search/data/xcube/track_b_erosita/dossiers/E1_ESO118-37.png)
- DESI Legacy DR10 optical cutout with exact `0.97"` `1σ` / `2.09"` `90%` eRASS1 error circles: [E1_ESO118-37_circle.png](file:///Users/raphaelcharriez/Desktop/Workspace/messenger-search/data/xcube/track_b_erosita/exact_cutouts/E1_ESO118-37_circle.png)
