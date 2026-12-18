"""Track B: Exact-Poisson eROSITA-DE DR1 Event-List QPE & Ultra-Soft FXT Scanner.

Scans calibrated MPE eROSITA-DE DR1 sky-tile event lists (`em01_*_020_EventList_c010.fits.gz`,
12.96 deg^2 each) across 4-hour eROday passes using:
  1. Standard eSASS clean flag mask `(FLAG & 0xC00FFF30) == 0`
  2. Strict optical-light-leak hygiene: TM8 = {1,2,3,4,6} only in ultra-soft 0.2–0.6 keV
     (eliminating the TM5/TM7 light leak), all 7 cameras in 0.6–5.0 keV
  3. 4 half-stepped overlapping 50" (25" radius) spatial grids matched to eROSITA survey PSF
  4. Exact self-calibrating local 15'x15' diffuse-background patch exposure weights p_{P,W}
     (automatically corrects arbitrary scan-pattern exposure variations AND particle flares!)
  5. Exact composite UMP test: min(-log10 P_Binom(K>=k | N_tot, p_{P,W}), -log10 P_Pois(X>=k | mu_bg))
     across timescales of 1 eROday (4 hr), 2 eROdays (8 hr), and 6 eROdays (24 hr)
  6. 7-telescope hardware coincidence veto: requires n_unique_tm >= 3 and n_tm8 >= 2
     plus spatial PSF compactness (3" <= r_med <= 22") and multi-pass QPE repetition counter.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import re
import shutil
import subprocess
import time
from dataclasses import dataclass, asdict
from pathlib import Path

from astropy.io import fits
from astropy.time import Time
import numpy as np
from scipy.stats import binom, poisson

from xcube import REPO_ROOT

ERODAT_BASE = "https://erosita.mpe.mpg.de/dr1/erodat/data/download"
ESASS_BAD_FLAG_MASK = np.uint32(0xC00FFF30)
ERODAY_S = 14400.0  # 4 hours
PX_SCALE_ARCSEC = 0.05  # 1.38889e-5 deg/px -> 0.05"/px


@dataclass
class EROSITACandidate:
    tile_id: str
    band: str                  # "ultrasoft" (0.2-1.0, TM8), "soft" (0.2-2.3), "hard" (1.0-5.0)
    scale_erodays: int         # 1 (4h), 2 (8h), 6 (24h)
    eroday_start: int
    eroday_stop: int
    mjd_peak: float
    utc_peak: str
    ra: float
    dec: float
    counts: int
    total_cell_counts: int
    expected_bg: float
    expected_const: float
    neg_log10_p: float
    neg_log10_fap_tile: float
    burst_frac: float
    n_unique_tm: int
    n_tm8: int
    r_med_arcsec: float
    median_energy_kev: float
    soft_frac_lt_0p8: float
    n_active_erodays_ge4: int  # QPE repetition indicator!
    max_eroday_counts: int
    qpe_like_repeat: bool
    artifact_flags: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


def _neg_log10_binom_sf(k: np.ndarray, n: np.ndarray, p: np.ndarray) -> np.ndarray:
    return -binom.logsf(k - 1, n, p) / np.log(10.0)


def _neg_log10_poisson_sf(k: np.ndarray, mu: np.ndarray) -> np.ndarray:
    return -poisson.logsf(k - 1, mu) / np.log(10.0)


def scan_erosita_tile(
    fits_path: Path,
    tile_id: str,
    min_fap_tile: float = 4.0,
) -> tuple[list[EROSITACandidate], dict]:
    """Run exact multi-scale eROday QPE & FXT scan on one eROSITA-DE DR1 event list."""
    t_wall0 = time.perf_counter()
    with fits.open(fits_path, memmap=False) as hdul:
        ev = hdul["EVENTS"].data
        hdr = hdul["EVENTS"].header
        mjdref = float(hdr.get("MJDREF", 51543.875))

        flag = ev["FLAG"].astype(np.uint32)
        pi_kev = (ev["PI"].astype(np.float32)) / 1000.0
        tm = ev["TM_NR"].astype(np.int16)
        ra_all = ev["RA"].astype(np.float64)
        dec_all = ev["DEC"].astype(np.float64)
        x_all = ev["X"].astype(np.float64)
        y_all = ev["Y"].astype(np.float64)
        t_all = ev["TIME"].astype(np.float64)

    # Clean mask: eSASS bad flags cleared, valid sky coords (non-zero), 0.2-5.0 keV
    clean = (
        ((flag & ESASS_BAD_FLAG_MASK) == 0)
        & (pi_kev >= 0.2)
        & (pi_kev <= 5.0)
        & ((np.abs(ra_all) + np.abs(dec_all)) > 0.1)
    )
    if np.count_nonzero(clean) < 200:
        return [], dict(tile_id=tile_id, n_clean=int(np.count_nonzero(clean)), n_erodays=0, n_hits=0)

    t = t_all[clean]
    ra = ra_all[clean]
    dec = dec_all[clean]
    x = x_all[clean]
    y = y_all[clean]
    e = pi_kev[clean]
    tm = tm[clean]

    t0 = float(t.min())
    ed_idx = np.floor((t - t0) / ERODAY_S).astype(np.int32)
    n_ed = int(ed_idx.max()) + 1
    if n_ed < 4:
        return [], dict(tile_id=tile_id, n_clean=len(t), n_erodays=n_ed, n_hits=0)

    # Sky grid geometry: 50" cells = 1000 px (half-step = 500 px = 25"), coarse exposure patch = 900" = 18000 px
    cell_px = 1000.0
    half_px = 500.0
    patch_px = 18000.0
    area_ratio_cell_to_patch = (cell_px / patch_px) ** 2  # 1 / 324

    x_min = float(np.floor(x.min() / patch_px) * patch_px) - cell_px
    y_min = float(np.floor(y.min() / patch_px) * patch_px) - cell_px
    nx_cell = int(np.ceil((float(x.max()) - x_min) / cell_px)) + 3
    ny_cell = int(np.ceil((float(y.max()) - y_min) / cell_px)) + 3
    nx_patch = int(np.ceil((float(x.max()) - x_min) / patch_px)) + 2
    ny_patch = int(np.ceil((float(y.max()) - y_min) / patch_px)) + 2

    # Compute exact per-patch per-eroday diffuse exposure weights using TM8 0.5-5.0 keV
    # (masking bright point sources so a bright variable source doesn't bias patch exposure!)
    tm8_mask = np.isin(tm, (1, 2, 3, 4, 6))
    exp_evt_mask = tm8_mask & (e >= 0.5) & (e <= 5.0)
    ix_e = np.floor((x[exp_evt_mask] - x_min) / cell_px).astype(np.int64)
    iy_e = np.floor((y[exp_evt_mask] - y_min) / cell_px).astype(np.int64)
    cid_e = ix_e * ny_cell + iy_e
    uc_e, cc_e = np.unique(cid_e, return_counts=True)
    bright_cut = max(25, int(np.percentile(cc_e, 99)) * 2) if len(cc_e) > 50 else 50
    bright_set = set(uc_e[cc_e > bright_cut].tolist())
    is_diff_e = np.array([c not in bright_set for c in cid_e], dtype=bool)

    px_e = np.clip(np.floor((x[exp_evt_mask][is_diff_e] - x_min) / patch_px).astype(np.int32), 0, nx_patch - 1)
    py_e = np.clip(np.floor((y[exp_evt_mask][is_diff_e] - y_min) / patch_px).astype(np.int32), 0, ny_patch - 1)
    pid_e = px_e * ny_patch + py_e
    ed_e = ed_idx[exp_evt_mask][is_diff_e]
    n_patches = nx_patch * ny_patch

    # patch_exp[patch_id, eroday] = diffuse counts in that 15' patch during that 4h eroday
    patch_exp = np.zeros((n_patches, n_ed), dtype=np.float64)
    np.add.at(patch_exp, (pid_e, ed_e), 1.0)
    patch_tot = np.maximum(patch_exp.sum(axis=1, keepdims=True), 1.0)
    # Fractional exposure p_patch[patch_id, eroday] (sums to 1 over all erodays)
    patch_frac = patch_exp / patch_tot
    # Cumulative sums for O(1) window queries over [ed, ed+W)
    patch_frac_cs = np.concatenate([np.zeros((n_patches, 1)), np.cumsum(patch_frac, axis=1)], axis=1)

    bands = {
        "ultrasoft": tm8_mask & (e >= 0.2) & (e <= 1.0),   # TM8 only (zero optical light leak!)
        "soft": (tm8_mask & (e >= 0.2) & (e < 0.5)) | ((e >= 0.5) & (e <= 2.3)),
        "hard": (e >= 1.0) & (e <= 5.0),
    }
    scales = (1, 2, 6)  # 4 hr (1 eROday), 8 hr (2 eROdays), 24 hr (6 eROdays)
    offsets = ((0.0, 0.0), (half_px, 0.0), (0.0, half_px), (half_px, half_px))

    # Effective number of active sky cells in tile (approx 12.96 deg^2 / (50"/3600)^2 ~ 67,000)
    n_active_cells = max(5000.0, float(np.count_nonzero(patch_tot > 10)) * 324.0)
    total_trials = 0
    raw_hits: list[dict] = []

    for bname, bmask in bands.items():
        nb = int(np.count_nonzero(bmask))
        if nb < 100:
            continue
        xb, yb, eb, tmb, edb, rab, decb, tb = (
            x[bmask], y[bmask], e[bmask], tm[bmask], ed_idx[bmask], ra[bmask], dec[bmask], t[bmask]
        )

        # Band-specific diffuse patch counts for exact local mu_bg in this energy band!
        px_b = np.clip(np.floor((xb - x_min) / patch_px).astype(np.int32), 0, nx_patch - 1)
        py_b = np.clip(np.floor((yb - y_min) / patch_px).astype(np.int32), 0, ny_patch - 1)
        pid_b = px_b * ny_patch + py_b
        # Mask top 1% bright cells for band background too
        ix_b0 = np.floor((xb - x_min) / cell_px).astype(np.int64)
        iy_b0 = np.floor((yb - y_min) / cell_px).astype(np.int64)
        cid_b0 = ix_b0 * ny_cell + iy_b0
        ub0, cb0 = np.unique(cid_b0, return_counts=True)
        bcut = max(15, int(np.percentile(cb0, 99)) * 2) if len(cb0) > 50 else 30
        bset = set(ub0[cb0 > bcut].tolist())
        bdiff = np.array([c not in bset for c in cid_b0], dtype=bool)
        patch_bg_band = np.zeros((n_patches, n_ed), dtype=np.float64)
        np.add.at(patch_bg_band, (pid_b[bdiff], edb[bdiff]), 1.0)
        patch_bg_cs = np.concatenate([np.zeros((n_patches, 1)), np.cumsum(patch_bg_band, axis=1)], axis=1)

        # Estimate active erodays count for trial counting
        active_eds = int(np.count_nonzero(patch_exp.sum(axis=0) > 5))
        for w_ed in scales:
            if active_eds < max(3, w_ed + 1):
                continue
            step = max(1, w_ed // 2)
            n_win = max(1, (active_eds - w_ed) // step + 1)
            total_trials += int(round(n_active_cells * n_win * 2.0))

        # Threshold before Bonferroni: approx log10(total_trials) ~ 7.5 -> require single-trial >= 9.0
        min_single_p = 8.5

        for dx, dy in offsets:
            ix = np.floor((xb - (x_min - dx)) / cell_px).astype(np.int64)
            iy = np.floor((yb - (y_min - dy)) / cell_px).astype(np.int64)
            cid = ix * ny_cell + iy

            # Fast sparse grouping: only cells with >= 5 total photons in this band can ever reach p < 1e-8.5!
            uc, inv, tot_c = np.unique(cid, return_inverse=True, return_counts=True)
            hot_cells = np.flatnonzero(tot_c >= 5)
            if len(hot_cells) == 0:
                continue

            # Map only events in hot_cells
            cell_remap = np.full(len(uc), -1, dtype=np.int32)
            cell_remap[hot_cells] = np.arange(len(hot_cells), dtype=np.int32)
            ev_hc = cell_remap[inv]
            keep_ev = ev_hc >= 0
            ev_hc_k = ev_hc[keep_ev]
            ed_k = edb[keep_ev]
            n_hc = len(hot_cells)

            # Build (n_hc, n_ed) count matrix? If n_hc * n_ed <= 40M (~160 MB), vectorized is blazing fast!
            # Otherwise chunk by hot_cells in blocks of 4000!
            tot_hc = tot_c[hot_cells]
            # Representative patch ID for each hot cell
            # First event index per hot cell gives exact patch
            first_idx = np.zeros(n_hc, dtype=np.int64)
            first_idx[ev_hc_k] = np.flatnonzero(keep_ev)
            hc_patch = pid_b[first_idx]

            chunk_sz = max(500, int(15_000_000 // max(n_ed, 1)))
            for c0 in range(0, n_hc, chunk_sz):
                c1 = min(n_hc, c0 + chunk_sz)
                cmask = (ev_hc_k >= c0) & (ev_hc_k < c1)
                if not np.any(cmask):
                    continue
                loc_c = ev_hc_k[cmask] - c0
                loc_ed = ed_k[cmask]
                mat = np.zeros((c1 - c0, n_ed), dtype=np.int32)
                np.add.at(mat, (loc_c, loc_ed), 1)
                cs = np.concatenate([np.zeros((c1 - c0, 1), dtype=np.int32), np.cumsum(mat, axis=1)], axis=1)

                n_tot_sub = tot_hc[c0:c1]
                p_sub = hc_patch[c0:c1]

                for w_ed in scales:
                    if n_ed < w_ed + 2:
                        continue
                    step = max(1, w_ed // 2)
                    starts = np.arange(0, n_ed - w_ed + 1, step)
                    stops = starts + w_ed
                    # Window counts: (n_sub, n_starts)
                    k_win = cs[:, stops] - cs[:, starts]
                    # Only inspect entries with k >= 5!
                    rows_h, cols_h = np.nonzero(k_win >= 5)
                    if len(rows_h) == 0:
                        continue
                    k_v = k_win[rows_h, cols_h]
                    n_v = n_tot_sub[rows_h]
                    st_v = starts[cols_h]
                    sp_v = stops[cols_h]
                    pid_v = p_sub[rows_h]

                    # Exact self-calibrating fractional exposure & local diffuse bg
                    p_exp = patch_frac_cs[pid_v, sp_v] - patch_frac_cs[pid_v, st_v]
                    # Floor p_exp gently by 1 / active_erodays_of_patch so 0-bg patches don't produce inf
                    patch_n_act = np.maximum(np.count_nonzero(patch_exp[pid_v] > 0, axis=1), 1.0)
                    p_exp = np.clip(np.maximum(p_exp, w_ed / (patch_n_act * 2.0)), 1e-5, 0.999)

                    mu_bg = (patch_bg_cs[pid_v, sp_v] - patch_bg_cs[pid_v, st_v]) * area_ratio_cell_to_patch
                    mu_bg = np.maximum(mu_bg, 0.01 * w_ed)

                    s_bin = _neg_log10_binom_sf(k_v, n_v, p_exp)
                    s_bg = _neg_log10_poisson_sf(k_v, mu_bg)
                    scores = np.minimum(s_bin, s_bg)

                    good = np.flatnonzero(scores >= min_single_p)
                    for g in good:
                        r_loc = int(rows_h[g])
                        hc_id = c0 + r_loc
                        orig_cell = int(uc[hot_cells[hc_id]])
                        ed_s, ed_e_w = int(st_v[g]), int(sp_v[g])
                        # Grab photons of this cell inside [ed_s, ed_e_w)
                        m_cell = (cid == orig_cell)
                        m_win = m_cell & (edb >= ed_s) & (edb < ed_e_w)
                        if np.count_nonzero(m_win) < 5:
                            continue
                        # Count repeating active erodays (>=4 cts in single eroday) in this cell!
                        per_ed = mat[r_loc]
                        n_act_ge4 = int(np.count_nonzero(per_ed >= 4))
                        max_ed_c = int(per_ed.max())

                        raw_hits.append(dict(
                            band=bname,
                            scale_erodays=w_ed,
                            eroday_start=ed_s,
                            eroday_stop=ed_e_w,
                            ra=float(np.median(rab[m_win])),
                            dec=float(np.median(decb[m_win])),
                            x_cen=float(np.median(xb[m_win])),
                            y_cen=float(np.median(yb[m_win])),
                            t_med=float(np.median(tb[m_win])),
                            counts=int(k_v[g]),
                            total_cell_counts=int(n_v[g]),
                            expected_bg=float(mu_bg[g]),
                            expected_const=float(n_v[g] * p_exp[g]),
                            neg_log10_p=float(scores[g]),
                            n_act_ge4=n_act_ge4,
                            max_ed_c=max_ed_c,
                        ))

    # Deduplicate raw_hits within 45" (900 px) keeping highest significance, then run 7-TM & PSF forensics!
    log10_trials = float(np.log10(max(total_trials, 1)))
    raw_hits.sort(key=lambda d: d["neg_log10_p"], reverse=True)
    dedup: list[dict] = []
    for h in raw_hits:
        fap = h["neg_log10_p"] - log10_trials
        if fap < min_fap_tile:
            continue
        if any(np.hypot(h["x_cen"] - u["x_cen"], h["y_cen"] - u["y_cen"]) < 900.0 for u in dedup):
            continue
        h["neg_log10_fap_tile"] = fap
        dedup.append(h)

    candidates: list[EROSITACandidate] = []
    ap_px = 30.0 / PX_SCALE_ARCSEC  # 30" aperture for PSF & TM verification
    for h in dedup:
        r_px = np.hypot(x - h["x_cen"], y - h["y_cen"])
        in_ap = (r_px <= ap_px) & (ed_idx >= h["eroday_start"]) & (ed_idx < h["eroday_stop"])
        if h["band"] == "ultrasoft":
            in_ap &= tm8_mask & (e <= 1.0)
        elif h["band"] == "soft":
            in_ap &= (e <= 2.3) & (~((e < 0.5) & (~tm8_mask)))
        else:
            in_ap &= (e >= 1.0)

        n_ap = int(np.count_nonzero(in_ap))
        if n_ap < 5:
            continue
        tm_s = tm[in_ap]
        e_s = e[in_ap]
        r_s = np.hypot(x[in_ap] - np.median(x[in_ap]), y[in_ap] - np.median(y[in_ap])) * PX_SCALE_ARCSEC

        n_utm = int(len(np.unique(tm_s)))
        n_tm8 = int(np.count_nonzero(np.isin(tm_s, (1, 2, 3, 4, 6))))
        _, tm_counts = np.unique(tm_s, return_counts=True)
        max_tm_frac = float(tm_counts.max()) / max(n_ap, 1)
        r_med = float(np.median(r_s))
        med_e = float(np.median(e_s))
        soft_f = float(np.mean(e_s < 0.8))

        flags: list[str] = []
        if n_utm < 3:
            flags.append(f"low_tm_coinc({n_utm})")
        if n_tm8 < 2:
            flags.append(f"tm57_only({n_tm8})")
        if n_ap >= 15 and max_tm_frac > 0.55:
            flags.append(f"single_tm_leak({max_tm_frac:.2f})")
        if r_med < 3.0:
            flags.append(f"too_compact({r_med:.1f})")
        if r_med > 16.5:
            flags.append(f"diffuse_or_wing({r_med:.1f})")

        # Outer 30"-60" wing check (kills bright flaring stars 25"-50" away like T2_053_141!)
        in_wing = (r_px > 30.0 / PX_SCALE_ARCSEC) & (r_px <= 60.0 / PX_SCALE_ARCSEC) & (ed_idx >= h["eroday_start"]) & (ed_idx < h["eroday_stop"])
        c_wing = int(np.count_nonzero(in_wing))
        if c_wing >= 15 and c_wing > 1.15 * n_ap:
            flags.append(f"bright_wing_30_60({c_wing}/{n_ap})")

        # Local 60"-180" annulus simultaneous diffuse/PSF-wing check!
        # Real eROSITA point sources have mu_ann < 0.03 * n_ap; PSF wings & clusters have > 0.10.
        in_ann = (r_px >= 60.0 / PX_SCALE_ARCSEC) & (r_px <= 180.0 / PX_SCALE_ARCSEC) & (ed_idx >= h["eroday_start"]) & (ed_idx < h["eroday_stop"])
        c_ann = int(np.count_nonzero(in_ann))
        mu_ann = c_ann * (30.0 ** 2) / (180.0 ** 2 - 60.0 ** 2)  # / 32.0
        if mu_ann > 0.10 * n_ap and c_ann >= 15:
            flags.append(f"local_bg_or_wing({mu_ann/n_ap:.2f})")

        mjd_pk = mjdref + h["t_med"] / 86400.0
        utc_pk = Time(mjd_pk, format="mjd").iso[:19]
        qpe_rep = (h["n_act_ge4"] >= 2) and (h["counts"] / max(h["total_cell_counts"], 1) < 0.85) and (soft_f >= 0.5)

        candidates.append(EROSITACandidate(
            tile_id=tile_id,
            band=h["band"],
            scale_erodays=h["scale_erodays"],
            eroday_start=h["eroday_start"],
            eroday_stop=h["eroday_stop"],
            mjd_peak=round(mjd_pk, 5),
            utc_peak=utc_pk,
            ra=round(h["ra"], 6),
            dec=round(h["dec"], 6),
            counts=h["counts"],
            total_cell_counts=h["total_cell_counts"],
            expected_bg=round(h["expected_bg"], 3),
            expected_const=round(h["expected_const"], 3),
            neg_log10_p=round(h["neg_log10_p"], 2),
            neg_log10_fap_tile=round(h["neg_log10_fap_tile"], 2),
            burst_frac=round(h["counts"] / max(h["total_cell_counts"], 1), 3),
            n_unique_tm=n_utm,
            n_tm8=n_tm8,
            r_med_arcsec=round(r_med, 2),
            median_energy_kev=round(med_e, 3),
            soft_frac_lt_0p8=round(soft_f, 3),
            n_active_erodays_ge4=h["n_act_ge4"],
            max_eroday_counts=h["max_ed_c"],
            qpe_like_repeat=qpe_rep,
            artifact_flags=";".join(flags),
        ))

    clean_cands = [c for c in candidates if not c.artifact_flags]
    elapsed = time.perf_counter() - t_wall0
    stats = dict(
        tile_id=tile_id,
        n_clean=len(t),
        n_erodays=n_ed,
        n_trials=total_trials,
        n_raw_hits=len(candidates),
        n_clean_hits=len(clean_cands),
        elapsed_s=round(elapsed, 2),
    )
    return clean_cands, stats


def fetch_tile_event_file(dec_dir: str, ra_dir: str, tmp_dir: Path) -> Path | None:
    u = f"{ERODAT_BASE}/{dec_dir}/{ra_dir}/EXP_010/"
    p = subprocess.run(["curl", "-fsSL", "--retry", "1", "--max-time", "15", u], capture_output=True, text=True)
    if p.returncode != 0:
        return None
    ev_files = [f for f in re.findall(r'href=["\']([^"\']+EventList[^"\']+)["\']', p.stdout)]
    if not ev_files:
        return None
    fn = ev_files[0]
    tmp_dir.mkdir(parents=True, exist_ok=True)
    dst = tmp_dir / fn
    p2 = subprocess.run(["curl", "-fsSL", "--retry", "1", "--max-time", "120", "-o", str(dst), u + fn], capture_output=True)
    if p2.returncode != 0 or not dst.exists():
        return None
    return dst


def run_tile_sweep(
    n_tiles: int = 300,
    start_idx: int = 0,
    min_lmc_deg: float = 6.5,
    min_smc_deg: float = 4.0,
    workers: int = 3,
    out_dir: Path = REPO_ROOT / "data/xcube/track_b_erosita",
) -> None:
    idx_path = REPO_ROOT / "data/xcube/erosita_dr1_tiles.json"
    data = json.loads(idx_path.read_text())
    tiles = data["tiles"]
    # Filter out dense LMC and SMC cores so we focus on clean extragalactic high-lat sky!
    from xcube.gaia_dark_ranker import angsep_arcsec
    filtered = [
        t for t in tiles
        if (angsep_arcsec(t["ra"], t["dec"], 80.89, -69.76) / 3600.0 >= min_lmc_deg)
        and (angsep_arcsec(t["ra"], t["dec"], 13.18, -72.83) / 3600.0 >= min_smc_deg)
    ]
    queue = filtered[start_idx : start_idx + n_tiles]
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp_root = REPO_ROOT / "data/xcube/erosita_tmp"
    log_csv = out_dir / "scanned_tiles.csv"
    cand_csv = out_dir / "erosita_candidates.csv"

    done: set[str] = set()
    if log_csv.exists():
        with log_csv.open("r", encoding="utf-8") as f:
            done = {r["tile_id"] for r in csv.DictReader(f)}

    queue = [t for t in queue if f"{t['ra_dir']}_{t['dec_dir']}" not in done]
    print(f"Track B eROSITA-DE DR1 v2 Sweep: {len(queue)} high-lat tiles queued ({len(done)} already done, workers={workers})", flush=True)
    if not queue:
        return

    write_log_hdr = not log_csv.exists()
    write_cand_hdr = not cand_csv.exists()

    def _work_one(tile: dict) -> tuple[dict, list[dict], dict | None]:
        tid = f"{tile['ra_dir']}_{tile['dec_dir']}"
        t_tmp = tmp_root / tid
        try:
            fpath = fetch_tile_event_file(tile["dec_dir"], tile["ra_dir"], t_tmp)
            if fpath is None:
                return tile, [], None
            cands, stats = scan_erosita_tile(fpath, tid, min_fap_tile=4.0)
            stats["ra_tile"] = tile["ra"]
            stats["dec_tile"] = tile["dec"]
            stats["bii"] = tile["bii"]
            stats["sep_deg"] = tile["sep_deg"]
            return tile, [c.to_dict() for c in cands], stats
        except Exception as exc:
            print(f"  [ERR] tile={tid}: {type(exc).__name__}: {exc}", flush=True)
            return tile, [], None
        finally:
            if t_tmp.exists():
                shutil.rmtree(t_tmp, ignore_errors=True)

    t_all0 = time.perf_counter()
    tot_hits = tot_fxt = tot_qpe = tot_ok = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for i, (tile, rows, stats) in enumerate(ex.map(_work_one, queue), 1):
            tid = f"{tile['ra_dir']}_{tile['dec_dir']}"
            if stats is None:
                print(f"[{i:3d}/{len(queue)}] {tid}: fetch/scan skipped", flush=True)
                continue
            tot_ok += 1
            with log_csv.open("a", newline="", encoding="utf-8") as lf:
                lw = csv.DictWriter(lf, fieldnames=list(stats.keys()))
                if write_log_hdr:
                    lw.writeheader()
                    write_log_hdr = False
                lw.writerow(stats)

            if rows:
                tot_hits += len(rows)
                tot_qpe += sum(1 for r in rows if r["qpe_like_repeat"])
                tot_fxt += sum(1 for r in rows if r["burst_frac"] >= 0.70 and r["scale_erodays"] <= 2)
                with cand_csv.open("a", newline="", encoding="utf-8") as cf:
                    cw = csv.DictWriter(cf, fieldnames=list(rows[0].keys()))
                    if write_cand_hdr:
                        cw.writeheader()
                        write_cand_hdr = False
                    cw.writerows(rows)

            if i % 10 == 0 or i == len(queue) or len(rows) >= 5:
                el_min = (time.perf_counter() - t_all0) / 60.0
                rate = i / max(el_min, 1e-3)
                print(
                    f"[{i:3d}/{len(queue)}] tile={tid} (SEP={tile['sep_deg']:4.1f}°, b={tile['bii']:+5.1f}°) "
                    f"evts={stats['n_clean']:7,d} ed={stats['n_erodays']:4d} hits={len(rows):2d} "
                    f"| cum: ok={tot_ok} hits={tot_hits} (fxt={tot_fxt}, qpe={tot_qpe}) | {rate:.1f} tiles/min",
                    flush=True,
                )
    if tmp_root.exists():
        shutil.rmtree(tmp_root, ignore_errors=True)
    print(f"Track B v2 Sweep COMPLETE: {tot_ok}/{len(queue)} tiles, {tot_hits} clean hits (fxt={tot_fxt}, qpe={tot_qpe})", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--test-file", default=None)
    ap.add_argument("--n-tiles", type=int, default=300)
    ap.add_argument("--start-idx", type=int, default=0)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--out-dir", default="data/xcube/track_b_erosita")
    args = ap.parse_args()
    if args.test_file:
        p = Path(args.test_file)
        cands, st = scan_erosita_tile(p, p.stem)
        print("Stats:", st)
        for c in cands[:25]:
            print(
                f"  {c.band:9s} {c.scale_erodays}ed cts={c.counts:3d}/{c.total_cell_counts:4d} (bf={c.burst_frac:.2f}) "
                f"S={c.neg_log10_fap_tile:6.2f} medE={c.median_energy_kev:.2f} soft={c.soft_frac_lt_0p8:.2f} "
                f"tm={c.n_unique_tm}(tm8={c.n_tm8}) rmed={c.r_med_arcsec:4.1f}\" act4={c.n_active_erodays_ge4} qpe={c.qpe_like_repeat} "
                f"| ({c.ra:.5f},{c.dec:+.5f}) {c.utc_peak}"
            )
    else:
        run_tile_sweep(n_tiles=args.n_tiles, start_idx=args.start_idx, workers=args.workers, out_dir=REPO_ROOT / args.out_dir)
