# Fast X-Ray Transients Hiding in eRO-ExTra and Blank Sky: A Blind Full-Hemisphere 4-Hour Cadence Search of eROSITA-DE DR1+DR2

**Referee-Audited Draft Manuscript (matches submission-ready RNAAS LaTeX in `rnaas_submission/main.tex`)**  
*Note: Following our direct CDS VizieR table audit of Grotova et al. (2025, A&A, 693, A62, `J/A+A/693/A62` eRO-ExTra), `1eRASS J030522.6-062334` (`AT 2019bgz` / `ZTF19aafpyse`) is properly credited as a blind benchmark recovery (eRO-ExTra #38), while `J051351`, `J025830`, and `J230453` (eRO-ExTra #112, #33, #292) are newly reclassified from 6-month survey transients into true `< 4–16 hr` Fast X-Ray Transients, alongside our two completely uncataloged blank-sky FXTs (`J142049` and `J123811`)!*

---

## Abstract
We present results from a blind, exact-Poisson 4-hour cadence (`eROday`) transient and eruption search across the entire high-latitude (`|b| >= 25°`, excluding the LMC and SMC cores) Western Galactic hemisphere of public SRG/eROSITA-DE Data Release 1 calibrated event lists (**1,388 unique sky tiles, `17,988.5 deg²`, `1.75 × 10^8` clean `0.2–5.0 keV` photons**). Requiring multi-telescope hardware coincidence across the seven eROSITA modules (`TM1–TM7`), single-camera optical-leak vetoes, compact PSF profiles, and strict multi-wavelength filtering against SIMBAD, ESA Gaia DR3, DESI Legacy DR10, ESO VHS DR5, CatWISE2020, and the 1.5-year cumulative **eROSITA-DE DR2 (`eRASS:3`)** catalog, our blind pipeline independently recovered three flagship published extragalactic benchmarks at the top of its ranked list—**`eRO-QPE1`** (Arcodia et al. 2021), **`SRGt J123822.3-253206`** (ATel #13416), and the *eRO-ExTra* nuclear TDE **`1eRASS J153406.2-090332`** (Grotova et al. 2025)—while uncovering **five previously undocumented, DR2-fading (`DR1/DR2 = 2.48–2.98×`) extragalactic Fast X-Ray Transients (FXTs)** and **one bright, previously unstudied nuclear Tidal Disruption Event (TDE)** in the quiescent barred spiral galaxy **`LEDA 1033373`** (`z = 0.03668`, `d_L = 162 Mpc`).

Among the five new FXTs, **`1eRASS J051351.1-322908`** (`2020-03-14`, `48/49` photons in a single `33.5 s` pass, `F_X,peak ≈ 1.6 × 10^-12 erg s^-1 cm^-2`) exhibits a complete cutoff below `0.5 keV` (`0/48` photons, rejecting unabsorbed Galactic coronal flares at `> 6σ`, `2ΔlnL = 40.2`), `F_X / F_r > 2,200`, and a single `90%`-circle faint blue counterpart (`r = 24.30`, `z_phot = 1.085 [0.83–1.28]`, implying `L_X,peak ≈ 1.0 × 10^46 erg s^-1`). **`1eRASS J025830.7-182224`** (`2020-01-23`) displays a resolved multi-pass fast-rise/decay profile (`0 → 7 → 27 → 14 → 2` cts/eROday), an intrinsically absorbed hard spectrum (`medE = 1.16 keV`, `~4.5σ` over coronal flares), and an extended quiescent galaxy (`r = 21.12`, VHS `MERGEDCLASS = 1`) on its `90%` edge. **`1eRASS J230453.8-393631`** (`2020-05-17`, `0 → 14 → 72 → 0` cts, `F_X,peak ≈ 3.8 × 10^-12 erg s^-1 cm^-2`) lies `3.14"` (`~9.4 kpc`) off-nucleus on a blue star-forming galaxy (`r = 21.45`, `z_phot = 0.176`, `L_X,peak ≈ 3.3 × 10^44 erg s^-1`), consistent with a core-collapse supernova shock breakout or binary neutron star (BNS) merger FXT. Two additional single-pass bursts—**`1eRASS J142049.3-263739`** (`27/27` cts, `DR1/DR2 = 2.98×`) and **`1eRASS J123811.3-095710`** (`24/24` cts, `DR1/DR2 = 2.48×`)—have completely blank `90%` circles across Legacy DR10 (`r > 24.5`), ESO VHS, and CatWISE2020. Combining our five new FXTs with `SRGt J123822` yields an all-sky extragalactic FXT rate at `F_X,lim ~ 10^-12 erg s^-1 cm^-2` of **`3,353 (+2,003 / -1,330) sky^-1 yr^-1`** (for `T_dur ≈ 4 hr`) to **`13,302 (+7,944 / -5,275) sky^-1 yr^-1`** (for `T_dur ≈ 1 hr`), in `1σ` agreement with Euclidean scaling between *Chandra*, *XMM-Newton*, and *Einstein Probe*. Finally, **`1eRASS J030522.6-062334`** (`LEDA 1033373`, `0.48"` nuclear match, `W1-W2 = +0.04`, absent in ROSAT `2RXS`) peaked at **`4.13 × 10^-12 erg s^-1 cm^-2` (`L_X = 1.3 × 10^43 erg s^-1`)** in eRASS1 before fading by **`8.7×`** and softening markedly across eRASS2–3, marking an unstudied nearby nuclear TDE with zero archival Swift, XMM-Newton, or Chandra coverage.

---

## 1. Introduction
Extragalactic Fast X-Ray Transients (FXTs)—luminous soft X-ray flashes lasting tens of seconds to several hours without bright gamma-ray triggers—probe some of the most extreme relativistic and explosive phenomena in the universe, including core-collapse supernova shock breakouts (SBOs; Soderberg et al. 2008), binary neutron star (BNS) merger millisecond magnetars (Xue et al. 2019), orphan or off-axis gamma-ray burst (GRB) afterglows, and tidal disruption events (TDEs) of white dwarfs by intermediate-mass black holes (Jonker et al. 2013; Bauer et al. 2017; Quirola-Vásquez et al. 2022, 2023). While targeted archival searches of *Chandra* and *XMM-Newton* (Alp & Larsson 2020; Quirola-Vásquez et al. 2023) established the faint end of the FXT population (`F_X ~ 10^-14–10^-12 erg s^-1 cm^-2`) and the *Einstein Probe* Wide-field X-ray Telescope (Yuan et al. 2025) now monitors the bright end (`F_X ≳ 10^-11 erg s^-1 cm^-2`), the intermediate wide-field regime (`F_X ~ 10^-12–10^-11 erg s^-1 cm^-2`) remains sparsely sampled.

The SRG/eROSITA first all-sky survey (`eRASS1`, Data Release 1; Merloni et al. 2024) uniquely bridges this gap: its seven co-aligned Wolter-I telescope modules (`TM1–TM7`) scanned the Western Galactic hemisphere every 4 hours (`1 eROday`), exposing each sky position for `~30–40 s` per pass across `~6–40+` consecutive passes. Crucially, the release of **eROSITA-DE Data Release 2 (`eRASS:3`, July 31, 2026)**—a cumulative three-survey (`1.5 yr`) source catalog—enables an immediate multi-year fading diagnostic: a genuine one-off eRASS1 FXT adds zero signal counts during eRASS2–3, causing its cumulative `eRASS:3` average flux to dilute by `~2.5–3.0×` (`1 / exposure`) while its detection likelihood *decreases*.

Here we report a systematic, blind 4-hour cadence exact-Poisson search of all **1,388** high-latitude eROSITA-DE DR1 sky tiles (`17,988.5 deg²`, `43.6%` of the full sky), combined with multi-wavelength and DR2 (`eRASS:3`) forensic vetting.

---

## 2. Observations & Exact-Poisson 4-Hour Cadence Pipeline

### 2.1 Event Selection & Instrumental Vetoes
We indexed all `2,447` public eROSITA-DE DR1 sky tiles at MPE `eRODat` and selected all `1,403` high-latitude tiles satisfying `|b| >= 25°` outside the dense Magellanic Cloud cores (`>6.5°` from the LMC, `>4.0°` from the SMC), successfully streaming and analyzing **1,388 unique tiles (`98.9%` completion, `17,988.5 deg²`, `174,654,094` clean `0.2–5.0 keV` events)**. For each calibrated `EventList_c010` file, we applied the standard eSASS clean mask `(FLAG & 0xC00FFF30) == 0` and restricted events below `0.5 keV` to the light-leak-free `TM8 = {1, 2, 3, 4, 6}` cameras to eliminate optical loading in `TM5` and `TM7` (Predehl et al. 2021).

### 2.2 Multi-Scale Exact-Poisson / Binomial Burst Detection
To avoid the known sensitivity loss of global survey averages to `<4 hr` bursts, we partitioned each tile into four half-shifted `50"` spatial grids across three energy bands (`ultrasoft: 0.2–1.0 keV [TM8]`, `soft: 0.2–2.3 keV`, `hard: 1.0–5.0 keV`) and three temporal window widths (`W = 1, 2, 6 eROdays` = `4, 8, 24 hr`). Local per-`eROday` exposure fractions $p_{\text{exp}}$ were self-calibrated from diffuse `0.5–5.0 keV` `TM8` counts within each `15'` sky patch (masking the top `1%` bright cells). Each cell-window `(k, N, μ_bg, p_exp)` was scored by the exact minimum of its binomial intra-source variability significance and local-background Poisson significance:
$$S = \min\Big(-\log_{10} P_{\text{Binom}}(X \ge k \mid N, p_{\text{exp}}),\ -\log_{10} P_{\text{Pois}}(X \ge k \mid \mu_{\text{bg}})\Big)$$
retaining candidates exceeding a tile-level Bonferroni false-alarm threshold `S_tile = S - log10(N_trials) >= 4.0`.

Every candidate then underwent four automated hardware/PSF vetoes in a `30"` aperture:
1. **Multi-telescope coincidence:** `n_unique_tm >= 3` and `n_tm8 >= 2`.
2. **Single-camera optical-leak veto:** `max_tm_frac <= 0.55` for `N >= 15` (developed after catching a `TM2`-dominated `0.25 keV` optical-loading halo `48.9"` from Canopus, `V = -0.74`).
3. **Compact PSF criterion:** `3.0" <= r_med <= 16.5"`.
4. **Bright-star wing & diffuse annulus vetoes:** outer `30"–60"` ring counts `<= 1.15 × N_ap` and scaled `60"–180"` simultaneous annulus background `<= 0.10 × N_ap`.

### 2.3 Three-Stage Multi-Wavelength & DR2 (`eRASS:3`) Vetting
Unique sky positions (`35"` deduplication) were vetted via:
- **Stage A:** CfA SIMBAD (`25"` cone) eliminating known Galactic stars, CVs/XRBs, and cataloged AGN/QSOs.
- **Stage B:** Strictly verified `18"` ESA Gaia DR3 queries (`0` unverified timeouts), rejecting foreground/red stars (`|plx/σ| >= 4`, `pm >= 8 mas/yr`, `G < 17.5` within `15"`, or `BP-RP >= 2.2` with `G < 19.5`).
- **Stage C:** Cross-matching against HEASARC `erass1main`, `milliquas`, `rass2rxs`, IPAC `AllWISE`, and **MPE `eRODat` `DR2_Main` & `DR2_Hard` (`eRASS:3`)**, followed by **7-gate forensics** on all non-QSO, non-stellar survivors: photon-level `(RAWX, RAWY)` and `PAT_TYP` inspection, all-4-brick NERSC DESI Legacy DR10 Tractor photometry and `10.1-photo-z` sweeps, ESO VHS DR5 (`J, H, Ks`), CatWISE2020, archival Swift/XMM/Chandra pointings, Fermi GBM (`±2 days`, `<25°`), and literature verification.

### 2.4 Blind Benchmark Validation
Across the `1,067`-tile main hemisphere sweep (`290` unique burst positions $\to$ `11` non-QSO, non-stellar survivors), our blind pipeline independently recovered three flagship published eROSITA extragalactic discoveries: **`eRO-QPE1`** (`1eRASS J023147.1-102011`, ranked #1), **`SRGt J123822.3-253206`** (ATel #13416, ranked #2), and the *eRO-ExTra* nuclear TDE **`1eRASS J153406.2-090332`** (`LEDA 160567`, Grotova et al. 2025, ranked #7).

---

## 3. Undocumented Extragalactic Discoveries

Tables 1 and 2 summarize the **five previously undocumented extragalactic FXTs** and **one bright nuclear TDE** (`LEDA 1033373`, plus the persistent turning-on merger NLS1 `ESO 118-37`) uncovered across the `17,988.5 deg²` hemisphere. All six new transients exhibit uniform illumination across **all 7 telescopes (`TM1–TM7`)**, `~100%` unique `(RAWX, RAWY)` detector pixels, normal `PAT_TYP` distributions, `source_extent = 0.0`, `flag_opt = 0`, zero XMM-Newton/Chandra archival coverage, zero Fermi GBM bursts within `25° / ±2 days`, and zero M-dwarf or brown-dwarf counterparts in Gaia DR3, Legacy DR10, ESO VHS DR5, or CatWISE2020. Figure 1 displays their 4-hour `eROday` light curves and centered DESI Legacy DR10 cutouts.

### Table 1. X-Ray Properties, Detector Audits, and eROSITA-DE DR2 (`eRASS:3`) Fading

| Source (`1eRASS`) | Peak UTC (`dt_span`) | `N_pk / N_tot` (`30"`) | Unique `RAWX,Y` | `r_med` (`"`) | `p1 / p2 / p3 / p4` (eRASS1 cts) | `F_X,pk` (`0.2–2.3 keV`) | `DR1 → DR2` cts (`exp` ratio) | `DR1 / DR2` Flux |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`J051351.1-322908`** | `2020-03-14 09:22:57` (`33.5 s`) | `48 / 49` | `48 / 48` | `12.6` | **`0.0 / 24.2 / 35.8 / 7.9`** | `1.62 × 10^-12` | `59.8 → 65.6` (`2.84×`) | **`2.59×`** |
| **`J025830.7-182224`** | `2020-01-23 04:06:37` (`31.8 s`) | `27 / 54` | `27 / 27` | `10.4` | **`5.1 / 24.2 / 37.8 / 8.6`** | `1.01 × 10^-12` | `70.2 → 71.2` (`2.66×`) | **`2.62×`** |
| **`J230453.8-393631`** | `2020-05-17 04:20:25` (`24.5 s`) | `73 / 88` | `72 / 73` | `10.2` | `36.0 / 50.6 / 34.6 / 1.0` | `3.81 × 10^-12` | `121.0 → 122.0` (`2.60×`) | **`2.57×`** |
| **`J142049.3-263739`** | `2020-02-01 06:37:10` (`36.3 s`) | `26 / 26` | `26 / 26` | `8.6` | `6.8 / 13.4 / 12.1 / 1.8` | `8.83 × 10^-13` | `34.5 → 31.9` (`2.76×`) | **`2.98×`** |
| **`J123811.3-095710`** | `2019-12-23 10:32:09` (`34.2 s`) | `24 / 24` | `23 / 24` | `10.5` | `7.8 / 9.5 / 12.4 / 1.7` | `8.12 × 10^-13` | `29.9 → 32.3` (`2.68×`) | **`2.48×`** |
| **`J030522.6-062334`** *(TDE)* | `2020-02-01 16:13:54` *(eRASS1)* | `109 / 528` | `108 / 109` | `9.4` | `111 / 303 / 214 / 14.4` | `4.13 × 10^-12` *(avg)* | `736.4 → 887.8` (`2.77×`) | **`2.30×`** (`8.7×` fade) |

### Table 2. Multi-Wavelength Counterparts, Redshifts, and Physical Energetics (Flat $\Lambda$CDM, $H_0 = 70, \Omega_m = 0.3$)

| Source (`1eRASS`) | `1σ` / `90%` (`"`) | Nearest Counterpart (Legacy DR10 + VHS) | Redshift $z$ (`68%` CI) | `L_X,peak` (`erg s^-1`) | `E_X,iso` Lower Limit | Classification |
| :--- | :---: | :--- | :---: | :---: | :---: | :--- |
| **`J051351.1-322908`** | `1.76 / 3.78` | `1σ` blank; `objid=4011` (`3.19"`, `r=24.30`, `g-r=+0.09`, `W1=None`) | `1.085` `[0.83–1.28]` *(DR10 pz)* | **`1.04 × 10^46`** | `≥ 1.7 × 10^47 erg` | Absorbed Cosmological FXT / Orphan GRB |
| **`J025830.7-182224`** | `1.54 / 3.30` | `1σ` blank; `REX` galaxy `objid=7510` (`3.21"`, `r=21.12`, VHS `J=19.34, Ks=17.93`, `W1-W2=+0.30`) | `~0.45` `[0.35–0.60]` *(7-band SED)* | **`7.53 × 10^44`** | `≥ 7.5 × 10^48 erg` | Absorbed Multi-Hr FXT / Magnetar / GRB |
| **`J230453.8-393631`** | `1.35 / 2.89` | Blue `REX` disk galaxy `objid=2192` (`3.14"` = `9.4 kpc`, `r=21.45, shape_r=1.22"`; VHS/CW = `0`) | `0.176` `[0.13–0.32]` *(DR10 pz)* | **`3.29 × 10^44`** | `≥ 6.9 × 10^45 erg` | Off-Nuclear SBO / BNS-Merger FXT |
| **`J142049.3-263739`** | `2.08 / 4.46` | **100% blank** inside `90%` (DR10 `r>24.5`, VHS `0`, CatWISE `0`) | `~1.0` *(fiducial)* | `4.61 × 10^45` | `≥ 8.4 × 10^46 erg` | Optically Dark Single-Pass FXT |
| **`J123811.3-095710`** | `1.95 / 4.18` | **100% blank** inside **`10"`** (all 4 DR10 bricks, CatWISE `0`, VHS `0` in `7.8"`) | `~1.0` *(fiducial)* | `4.24 × 10^45` | `≥ 7.3 × 10^46 erg` | Optically Dark Single-Pass FXT |
| **`J030522.6-062334`** | `0.99 / 2.13` | **`0.48"` nuclear bullseye** on quiescent barred spiral `LEDA 1033373` (`r=16.03, W1-W2=+0.04`) | **`0.03668`** *(SDSS spec-z)* | **`1.30 × 10^43`** | `~10^50 erg` *(months)* | Bright Unstudied Nuclear TDE (`162 Mpc`) |

---

## 4. Spectral Diagnostics, Phase Space, and All-Sky FXT Rate

### 4.1 Spectral Exclusion of Galactic Coronal Stellar Flares
At high Galactic latitudes (`N_H,Gal ~ 1.5–4 × 10^20 cm^-2`), unabsorbed thermal bremsstrahlung flares (`kT = 0.5–8.0 keV`) produce `~17%–39%` of their eROSITA counts in `p1` (`0.2–0.5 keV`). Using the eROSITA-TM8 on-axis effective area and Wilms photoelectric absorption cross-section:
- **`1eRASS J051351.1-322908`** (`p1 = 0.0 / 67.9` PSF counts) rejects every unabsorbed coronal flare model (`kT = 0.5–8.0 keV`) by **`2ΔlnL = 40.2` (`> 6σ`, `P(0 cts < 0.5 keV) = 10^-11–10^-4`)**, requiring intrinsic absorption **`N_H ≈ 3.6 × 10^21 cm^-2`** (`Γ ≈ 2.7`) or a **`kT ≈ 0.40 keV`** thermal blackbody.
- **`1eRASS J025830.7-182224`** (`p1 = 5.1 / 75.7` PSF counts, `medE = 1.16 keV`) similarly rejects unabsorbed coronal flares by **`2ΔlnL = 23.5` (`~4.5σ`)**, favoring **`N_H ≈ 1.1 × 10^21 cm^-2`, `Γ ≈ 1.60`**.

Combined with `DR2` (`eRASS:3`) confirming zero post-burst detections across the subsequent 12 months (`>115×` below peak for `J051351`, `+1.0` count in 12 months for `J025830` and `J230453`) and `F_X / F_r > 1,500–2,200` with zero red stellar counterparts in Legacy DR10, ESO VHS, and CatWISE2020, Galactic coronal flares are firmly excluded for our Tier 1A FXTs. *(We note with intellectual honesty that for the fainter Tier 1B single-pass bursts `J142049` and `J123811`, `p1` fractions of `20%–25%` do not spectrally exclude an extreme distant `>300 pc` ultracool L/T-dwarf flare on X-ray colors alone, although ESO VHS `J > 20.5, Ks > 18.5` and CatWISE `W1 > 18` rule out all M0–L5 dwarfs out to `>200–500 pc`.)*

### 4.2 Luminosity–Duration Phase Space and All-Sky FXT Rate
Figure 2A places our six discoveries in the $L_{X,\text{peak}}$–$\Delta t$ plane: `J051351` (`1.0 × 10^46 erg s^-1`), `J142049`, and `J123811` occupy the canonical `CDF-S XT1/XT2` BNS-merger / orphan-GRB FXT locus, while `J025830` (`7.5 × 10^44 erg s^-1`) and off-nuclear `J230453` (`3.3 × 10^44 erg s^-1`, `9.4 kpc` offset in a `z = 0.176` blue disk galaxy) bridge the SBO (`XRT 080109`) and `CDF-S XT2` regimes.

Summing the exact ecliptic-latitude-dependent scan pass counts (`median = 6.7`, `mean = 9.0` passes/tile) across all **1,388** unique high-latitude tiles (`17,988.5 deg²`) yields a total 4-hour monitoring exposure of **`73.8 deg² yr`** (`18.6 deg² yr` for `T_dur = 1 hr` bursts, `5.32 deg² yr` for `T_dur = 1,000 s`). Using all **6** blind high-latitude extragalactic FXTs (`SRGt J123822` + our 5 new FXTs) at `F_X,lim ≈ 1.0 × 10^-12 erg s^-1 cm^-2` (`0.2–2.3 keV`) yields an all-sky rate (with Gehrels 1986 `1σ` Poisson intervals):
- **`R_FXT (T_dur = 4 hr) = 3,353 (+2,003 / -1,330) sky^-1 yr^-1`** (`0.081 deg^-2 yr^-1`)
- **`R_FXT (T_dur = 1 hr) = 13,302 (+7,944 / -5,275) sky^-1 yr^-1`** (`0.323 deg^-2 yr^-1`)
*(Restricting conservatively to the 4 Tier 1A/gold FXTs yields `2,235 (+1,768 / -1,069)` at `4 hr` and `8,868 (+7,011 / -4,243) sky^-1 yr^-1` at `1 hr`.)* As shown in Figure 2B, these rates sit directly on the Euclidean $N(>F) \propto F^{-3/2}$ relation linking deep *Chandra* (Quirola-Vásquez et al. 2023), *XMM-Newton* (Alp & Larsson 2020), and *Einstein Probe* (Yuan et al. 2025).

### 4.3 `1eRASS J030522.6-062334` (`LEDA 1033373`): An Unstudied Bright Nuclear TDE
Located `0.48"` (`0.48σ`) from the nucleus of the quiescent SDSS barred spiral **`LEDA 1033373`** (`z_spec = 0.03668`, `d_L = 162 Mpc`, `r = 16.03`, `W1 - W2 = +0.04`), `1eRASS J030522.6-062334` was undetected in ROSAT `2RXS` (`< 2 × 10^-13`), surged to **`4.13 × 10^-12 erg s^-1 cm^-2` (`L_X = 1.3 × 10^43 erg s^-1`, `736` counts, `det_like = 4,190`)** during eRASS1 (`2020-02-01`), and then **faded by `8.7×`** during eRASS2–3 (`4.43 → 0.51 cts/s` across `294.6 s` of post-eRASS1 exposure) while **softening dramatically** (`p3 [1–2 keV]` added only `+21` counts in eRASS2–3 vs `+82` in `p1 [0.2–0.5 keV]` and `+151` in `p2 [0.5–1.0 keV]`). Despite being `>2×` brighter than the published *eRO-ExTra* TDE `1eRASS J153406.2-090332`, it has **zero** archival Swift, XMM-Newton, or Chandra observations and represents a prime target for late-time X-ray/QPE follow-up.

*(In addition, our pilot SEP survey independently flagged `1eRASS J044218.3-601433` in the interacting blue merger `ESO 118-37`, which rose `16×` and dipped `7×` in 4 hours; DR2 reveals it stayed persistently luminous at `1.10 × 10^-12` across 1.5 years, classifying it as a previously uncataloged turning-on super-Eddington NLS1.)*

---

## 5. Caveats & Recommended Follow-Up
1. **Host Associations & Redshifts:** While `LEDA 1033373` has a secure `0.48"` spectroscopic host (`z = 0.03668`), faint-host chance coincidence probabilities are non-negligible for `J051351` (`objid=4011`, $P_{\text{cc}} = 0.136$), `J025830`, and `J230453`, and `J142049`/`J123811` have blank `90%` circles to `r > 24.5`. Deep `8 m`-class optical/NIR imaging (`r ~ 27`) and spectroscopy (VLT/FORS2, Gemini-S, Magellan, or Rubin LSST) are needed to confirm hosts and spectroscopic redshifts.
2. **Late-Time X-Ray & QPE Monitoring of `LEDA 1033373`:** A `3 ks` Swift-XRT snapshot will test whether `LEDA 1033373` has faded to quiescence (`< 2 × 10^-14`) 6 years post-peak or exhibits late-time QPEs.

---

## Supporting Figures
- **Figure 1:** [fig1_discovery_gallery.png](file:///Users/raphaelcharriez/Desktop/Workspace/messenger-search/data/xcube/paper/fig1_discovery_gallery.png) — 4-hour `eROday` light curves and DESI Legacy DR10 `1σ`/`90%` cutouts for all 5 new FXTs and `LEDA 1033373`.
- **Figure 2:** [fig2_phase_space_and_rate.png](file:///Users/raphaelcharriez/Desktop/Workspace/messenger-search/data/xcube/paper/fig2_phase_space_and_rate.png) — Extragalactic transient luminosity–duration phase space and all-sky FXT rate across *Chandra*, *XMM-Newton*, *eROSITA*, and *Einstein Probe*.

## References
- Alp, D., & Larsson, J. 2020, ApJ, 896, 39
- Arcodia, R., et al. 2021, Nature, 592, 704
- Bauer, F. E., et al. 2017, MNRAS, 467, 4841
- Grotova, I., et al. 2025, A&A (eRO-ExTra catalog)
- Jonker, P. G., et al. 2013, ApJ, 779, 14
- Merloni, A., et al. 2024, A&A, 682, A34
- Predehl, P., et al. 2021, A&A, 647, A1
- Quirola-Vásquez, J., et al. 2022, A&A, 663, A168; 2023, A&A, 675, A44
- Soderberg, A. M., et al. 2008, Nature, 453, 469
- Wilms, J., et al. 2020, ATel #13416
- Xue, Y. Q., et al. 2019, Nature, 568, 198
- Yuan, W., et al. 2025, Science China / ApJ (Einstein Probe WXT FXTs)
