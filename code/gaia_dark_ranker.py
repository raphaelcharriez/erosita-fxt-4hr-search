"""Phase 4+: Automated Gaia-Dark Extragalactic FXT & Quiescent-Galaxy QPE Ranker.

Pools candidates across all scanned Project X-Cube runs (`dev`, `val`, `holdout`),
enforces uniform v2 artifact vetoes (re-evaluating saved FITS from v1 runs),
deduplicates unique sky positions (20"), and runs a strict 2-stage rate-limit-safe
cross-match:
  Stage A (fast, concurrent): CfA SIMBAD + HEASARC 2SXPS + LSXPS + eRASS1 + MilliQuas
  Stage B (polite, verified): ESA Gaia DR3 (explicitly tracking query success so a
      timeout NEVER masquerades as "Gaia-dark")
  Stage C (deep survivors):   HEASARC 4XMM-DR14 (`xmmssc`) + Chandra CSC (`csc`)

Outputs:
  - `all_unique_serendipitous_vetted.csv`
  - `gaia_dark_extragalactic_fxts.csv` (highest-priority optically dark FXTs & dips)
  - `quiescent_galaxy_qpe_candidates.csv` (soft nuclear / host-galaxy eruptions)
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import io
import json
import subprocess
import time
from pathlib import Path
from urllib.parse import urlencode

from astropy.table import Table
import numpy as np

from xcube import REPO_ROOT, load_config
from xcube.artifacts import evaluate_candidate_artifacts
from xcube.ingest import load_pc_event_file
from xcube.poisson_scan import Candidate

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD_TAP = "https://simbad.harvard.edu/simbad/sim-tap/sync"
HEASARC_TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"


def angsep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    r1, d1, r2, d2 = np.deg2rad([ra1, dec1, ra2, dec2])
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return float(np.rad2deg(np.arccos(np.clip(c, -1.0, 1.0))) * 3600.0)


def _tap_json_checked(endpoint: str, adql: str, timeout: int = 15, retries: int = 3) -> tuple[bool, list[dict]]:
    url = endpoint + "?" + urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}
    )
    for attempt in range(retries):
        proc = subprocess.run(
            ["curl", "-fsSL", "--max-time", str(timeout), url],
            capture_output=True,
            text=True,
        )
        if proc.returncode == 0 and proc.stdout.strip():
            try:
                payload = json.loads(proc.stdout)
                cols = [c["name"] for c in payload.get("metadata", [])]
                rows = [dict(zip(cols, r)) for r in payload.get("data", [])]
                return True, rows
            except json.JSONDecodeError:
                pass
        if attempt + 1 < retries:
            time.sleep(1.5 * (attempt + 1))
    return False, []


def _heasarc_cone(table: str, cols: str, ra: float, dec: float, radius_arcsec: float) -> list[dict]:
    r_deg = radius_arcsec / 3600.0
    q = (
        f"SELECT TOP 5 {cols} FROM {table} "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_deg:.6f}))=1"
    )
    url = HEASARC_TAP + "?" + urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": q})
    proc = subprocess.run(
        ["curl", "-fsSL", "--max-time", "12", "--retry", "1", url],
        capture_output=True,
    )
    if proc.returncode != 0 or b'value="ERROR"' in proc.stdout or not proc.stdout:
        return []
    try:
        t = Table.read(io.BytesIO(proc.stdout), format="votable", use_names_over_ids=True)
    except Exception:
        return []
    out = []
    for row in t:
        d = {c: row[c] for c in t.colnames}
        d["sep"] = angsep_arcsec(ra, dec, float(d["ra"]), float(d["dec"]))
        out.append(d)
    out.sort(key=lambda r: r["sep"])
    return out


def query_gaia_verified(ra: float, dec: float, radius_arcsec: float = 30.0) -> tuple[bool, list[dict]]:
    """Query ESA Gaia DR3 with strict status verification (never confuses failure with empty sky)."""
    r_deg = radius_arcsec / 3600.0
    q = (
        f"SELECT TOP 15 source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, parallax_over_error, pm, ruwe "
        f"FROM gaiadr3.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_deg:.6f}))"
    )
    ok, rows = _tap_json_checked(GAIA_TAP, q, timeout=15, retries=3)
    if not ok:
        return False, []
    for r in rows:
        r["sep"] = angsep_arcsec(ra, dec, float(r["ra"]), float(r["dec"]))
    rows.sort(key=lambda r: r["sep"])
    return True, rows


def query_simbad(ra: float, dec: float, radius_arcsec: float = 20.0) -> list[dict]:
    r_deg = radius_arcsec / 3600.0
    q = (
        f"SELECT TOP 5 main_id, otype, ra, dec "
        f"FROM basic "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_deg:.6f}))=1"
    )
    ok, rows = _tap_json_checked(SIMBAD_TAP, q, timeout=12, retries=2)
    if not ok:
        return []
    for r in rows:
        r["sep"] = angsep_arcsec(ra, dec, float(r["ra"]), float(r["dec"]))
    rows.sort(key=lambda r: r["sep"])
    return rows


def _row_to_candidate(r: dict) -> Candidate:
    return Candidate(
        obsid=r["obsid"],
        kind=r["kind"],
        band=r["band"],
        timescale_s=float(r["timescale_s"]),
        t_start=float(r["t_start"]),
        t_stop=float(r["t_stop"]),
        live_s=float(r["live_s"]),
        ra=float(r["ra"]),
        dec=float(r["dec"]),
        x_cen=float(r["x_cen"]),
        y_cen=float(r["y_cen"]),
        counts=int(float(r["counts"])),
        expected=float(r["expected"]),
        neg_log10_p=float(r["neg_log10_p"]),
        n_trials_obs=int(float(r["n_trials_obs"])),
        neg_log10_fap_obs=float(r["neg_log10_fap_obs"]),
        bg_flare_factor=float(r["bg_flare_factor"]),
        total_cell_counts=int(float(r["total_cell_counts"])),
        dist_to_target_arcsec=float(r["dist_to_target_arcsec"]),
        is_serendipitous=(str(r["is_serendipitous"]).lower() == "true"),
        n_photons_20arcsec=int(float(r.get("n_photons_20arcsec", 0))),
        n_unique_detpix=int(float(r.get("n_unique_detpix", 0))),
        r_med_px=float(r.get("r_med_px", 0.0)),
        max_pix_frac=float(r.get("max_pix_frac", 0.0)),
        max_detx_frac=float(r.get("max_detx_frac", 0.0)),
        frac_below_0p5kev=float(r.get("frac_below_0p5kev", 0.0)),
        median_energy_kev=float(r.get("median_energy_kev", 0.0)),
        hardness_ratio=float(r.get("hardness_ratio", 0.0)),
        artifact_flags=r.get("artifact_flags", ""),
    )


def load_pooled_candidates_v2_clean(run_names: list[str], cfg: dict) -> list[dict]:
    """Load candidates across runs and re-apply v2 vetoes uniformly to v1 runs."""
    runs_root = REPO_ROOT / cfg["storage"]["data_root"] / "runs"
    kept: list[dict] = []
    n_total = 0
    n_v2_vetoed = 0

    for run_name in run_names:
        rdir = runs_root / run_name
        cpath = rdir / "candidates.csv"
        if not cpath.exists():
            print(f"[skip] {cpath} not found", flush=True)
            continue
        raw_dir = rdir / "flagged_raw"
        raw_map = {p.name[2:13]: p for p in raw_dir.glob("sw*pc*evt*")} if raw_dir.exists() else {}
        obs_cache: dict[str, object] = {}

        rows = list(csv.DictReader(cpath.open("r", encoding="utf-8")))
        n_total += len(rows)
        is_v1_run = run_name in ("dev_full_highlat", "val_blind_6000", "holdout_2023_2026")

        for r in rows:
            r = dict(r)
            r["run_name"] = run_name
            oid = r["obsid"]
            if is_v1_run and oid in raw_map:
                if oid not in obs_cache:
                    obs_cache[oid] = load_pc_event_file(raw_map[oid], cfg)
                c = _row_to_candidate(r)
                c = evaluate_candidate_artifacts(obs_cache[oid], c, cfg)
                bad = [fl for fl in c.artifact_flags.split(";") if fl and fl != "pileup_regime"]
                if bad:
                    n_v2_vetoed += 1
                    continue
                r["artifact_flags"] = c.artifact_flags
            kept.append(r)
        obs_cache.clear()
        print(f"Loaded `{run_name}`: {len(rows)} raw -> running total clean={len(kept)} (v2_vetoed={n_v2_vetoed})", flush=True)

    print(f"Total pooled v2-clean hits: {len(kept)} / {n_total} (vetoed {n_v2_vetoed} v1 artifacts)", flush=True)
    return kept


def cluster_unique_sky(rows: list[dict], radius_arcsec: float = 20.0) -> list[dict]:
    """Group detections within 20\" into unique sky positions, keeping peak hit metadata."""
    # Prefer highest significance; keep summary of repeat observations
    ordered = sorted(rows, key=lambda r: float(r["neg_log10_fap_obs"]), reverse=True)
    clusters: list[dict] = []
    for r in ordered:
        ra, dec = float(r["ra"]), float(r["dec"])
        matched = None
        for cl in clusters:
            if angsep_arcsec(ra, dec, cl["ra"], cl["dec"]) <= radius_arcsec:
                matched = cl
                break
        if matched is None:
            cts = int(float(r["counts"]))
            tot = max(int(float(r["total_cell_counts"])), 1)
            clusters.append(
                dict(
                    ra=ra,
                    dec=dec,
                    best_obsid=r["obsid"],
                    best_run=r["run_name"],
                    best_split=r.get("split", ""),
                    obs_name=r.get("obs_name", ""),
                    obs_ym=r.get("obs_ym", ""),
                    kind=r["kind"],
                    band=r["band"],
                    timescale_s=float(r["timescale_s"]),
                    counts=cts,
                    total_cell_counts=tot,
                    burst_frac=round(cts / tot, 3) if r["kind"] == "burst" else 0.0,
                    neg_log10_fap_obs=round(float(r["neg_log10_fap_obs"]), 3),
                    dist_to_target_arcsec=round(float(r["dist_to_target_arcsec"]), 1),
                    is_serendipitous=(str(r["is_serendipitous"]).lower() == "true"),
                    r_med_px=round(float(r["r_med_px"]), 2),
                    median_energy_kev=round(float(r["median_energy_kev"]), 2),
                    hardness_ratio=round(float(r["hardness_ratio"]), 2),
                    frac_below_0p5kev=round(float(r["frac_below_0p5kev"]), 2),
                    n_hits=1,
                    n_obs_burst=1 if r["kind"] == "burst" else 0,
                    n_obs_dip=1 if r["kind"] == "dip" else 0,
                    obsids_set={r["obsid"]},
                    runs_set={r["run_name"]},
                )
            )
        else:
            matched["n_hits"] += 1
            if r["obsid"] not in matched["obsids_set"]:
                matched["obsids_set"].add(r["obsid"])
                if r["kind"] == "burst":
                    matched["n_obs_burst"] += 1
                else:
                    matched["n_obs_dip"] += 1
            matched["runs_set"].add(r["run_name"])

    for cl in clusters:
        cl["n_unique_obs"] = len(cl["obsids_set"])
        cl["all_obsids"] = ";".join(sorted(cl["obsids_set"])[:10])
        cl["all_runs"] = ";".join(sorted(cl["runs_set"]))
        del cl["obsids_set"]
        del cl["runs_set"]
    return clusters


def stage_a_catalog_vet(cl: dict) -> dict:
    """Fast concurrent SIMBAD + 2SXPS + LSXPS + eRASS1 + MilliQuas lookup."""
    ra, dec = cl["ra"], cl["dec"]
    sim = query_simbad(ra, dec, 20.0)
    sx = _heasarc_cone("swift2sxps", "name, ra, dec", ra, dec, 20.0)
    lsx = _heasarc_cone("swiftlsxps", "name, ra, dec", ra, dec, 20.0)
    er = _heasarc_cone("erass1main", "name, ra, dec", ra, dec, 25.0)
    mq = _heasarc_cone("milliquas", "name, ra, dec, redshift", ra, dec, 15.0)

    out = dict(cl)
    out["simbad_id"] = str(sim[0].get("main_id", "")).strip() if sim else ""
    out["simbad_otype"] = str(sim[0].get("otype", "")).strip() if sim else ""
    out["simbad_sep"] = round(float(sim[0]["sep"]), 2) if sim else ""
    out["sxps_id"] = str(sx[0].get("name", "")).strip() if sx else ""
    out["sxps_sep"] = round(float(sx[0]["sep"]), 2) if sx else ""
    out["lsxps_id"] = str(lsx[0].get("name", "")).strip() if lsx else ""
    out["lsxps_sep"] = round(float(lsx[0]["sep"]), 2) if lsx else ""
    out["erass1_id"] = str(er[0].get("name", "")).strip() if er else ""
    out["erass1_sep"] = round(float(er[0]["sep"]), 2) if er else ""
    out["milliquas_id"] = str(mq[0].get("name", "")).strip() if mq else ""
    out["milliquas_z"] = str(mq[0].get("redshift", "")) if mq else ""

    otype = out["simbad_otype"]
    oup = otype.upper()
    if any(k in oup for k in ("LXB", "HXB", "XB", "CV", "DN*", "AM*", "PSR", "SGR", "AXP", "NS*")):
        out["stage_a_class"] = "KNOWN_XRB_CV_MAGNETAR"
    elif oup in ("GB", "GRB", "SN*", "SN", "TR*") or "GRB" in oup or "SN*" in oup:
        out["stage_a_class"] = "KNOWN_GRB_TRANSIENT"
    elif oup in ("QSO", "AGN", "SY1", "SY2", "SYG", "BLL", "BLA", "BZQ", "BZG", "RGA", "Q?"):
        out["stage_a_class"] = "KNOWN_AGN_QSO"
    elif out["milliquas_id"]:
        out["stage_a_class"] = "KNOWN_AGN_QSO"
    elif oup in ("G", "GAL", "LIN", "IG", "GIN", "GCL", "SCG", "PA*", "HII"):
        out["stage_a_class"] = "GALAXY_HOST"
    elif ("*" in otype or oup in ("PM*", "FL*", "BY*", "RS*", "ER*", "EB*", "WD*", "LM*", "TT*", "Y*O")) and (float(out["simbad_sep"]) <= 15.0):
        out["stage_a_class"] = "KNOWN_GALACTIC_STAR"
    else:
        out["stage_a_class"] = "NEEDS_GAIA_CHECK"
    return out


def stage_b_gaia_and_deep_xray(row: dict) -> dict:
    """Polite verified Gaia DR3 query + 4XMM/CSC check on non-stellar survivors."""
    ra, dec = row["ra"], row["dec"]
    ok, gaia = query_gaia_verified(ra, dec, 30.0)
    row = dict(row)
    row["gaia_status"] = "OK" if ok else "QUERY_FAILED"
    row["gaia_n_10arcsec"] = 0
    row["gaia_nearest_id"] = ""
    row["gaia_nearest_sep"] = ""
    row["gaia_nearest_g"] = ""
    row["gaia_nearest_bprp"] = ""
    row["gaia_nearest_plx_snr"] = ""
    row["gaia_nearest_pm"] = ""
    row["gaia_brightest_g_30"] = ""
    row["gaia_class"] = "QUERY_FAILED"
    row["xmm_id"] = ""
    row["csc_id"] = ""
    row["legacy_survey_url"] = (
        f"https://www.legacysurvey.org/viewer?ra={ra:.5f}&dec={dec:.5f}&layer=ls-dr10&zoom=15"
    )

    if not ok:
        return row

    valid_g = [g for g in gaia if g.get("phot_g_mean_mag") is not None]
    if valid_g:
        bright = min(valid_g, key=lambda g: float(g["phot_g_mean_mag"]))
        row["gaia_brightest_g_30"] = round(float(bright["phot_g_mean_mag"]), 2)

    within_10 = [g for g in gaia if g["sep"] <= 10.0]
    row["gaia_n_10arcsec"] = len(within_10)

    if within_10:
        g0 = within_10[0]
        row["gaia_nearest_id"] = str(g0.get("source_id", ""))
        row["gaia_nearest_sep"] = round(float(g0["sep"]), 2)
        row["gaia_nearest_g"] = round(float(g0["phot_g_mean_mag"]), 2) if g0.get("phot_g_mean_mag") is not None else ""
        row["gaia_nearest_bprp"] = round(float(g0["bp_rp"]), 2) if g0.get("bp_rp") is not None else ""
        row["gaia_nearest_plx_snr"] = round(float(g0["parallax_over_error"]), 2) if g0.get("parallax_over_error") is not None else ""
        row["gaia_nearest_pm"] = round(float(g0["pm"]), 2) if g0.get("pm") is not None else ""

    # Optical loading veto: G < 11 within 30"
    if row["gaia_brightest_g_30"] != "" and float(row["gaia_brightest_g_30"]) < 11.0 and row["stage_a_class"] == "NEEDS_GAIA_CHECK":
        row["gaia_class"] = "OPTICAL_LOADING_RISK"
        return row

    # Check if ANY Gaia source within 10" is a confirmed Galactic star (parallax or proper motion or bright)
    is_star = False
    for g in within_10:
        plx_snr = abs(float(g["parallax_over_error"])) if g.get("parallax_over_error") is not None else 0.0
        pm = float(g["pm"]) if g.get("pm") is not None else 0.0
        gmag = float(g["phot_g_mean_mag"]) if g.get("phot_g_mean_mag") is not None else 99.0
        if plx_snr >= 4.0 or pm >= 8.0 or (gmag < 17.0 and g["sep"] <= 7.0):
            is_star = True
            # Report the stellar counterpart if it wasn't g0
            row["gaia_nearest_id"] = str(g.get("source_id", ""))
            row["gaia_nearest_sep"] = round(float(g["sep"]), 2)
            row["gaia_nearest_g"] = round(gmag, 2) if gmag < 90 else ""
            row["gaia_nearest_plx_snr"] = round(plx_snr, 2)
            row["gaia_nearest_pm"] = round(pm, 2)
            break

    if is_star:
        row["gaia_class"] = "GAIA_GALACTIC_STAR"
    elif within_10:
        row["gaia_class"] = "GAIA_FAINT_EXTRAGALACTIC_OR_HOST"
    else:
        row["gaia_class"] = "GAIA_DARK"

    # For genuine Gaia-dark or extragalactic-host survivors, also query 4XMM & Chandra CSC!
    if row["gaia_class"] in ("GAIA_DARK", "GAIA_FAINT_EXTRAGALACTIC_OR_HOST"):
        xmm = _heasarc_cone("xmmssc", "name, ra, dec", ra, dec, 15.0)
        csc = _heasarc_cone("csc", "name, ra, dec", ra, dec, 15.0)
        row["xmm_id"] = str(xmm[0].get("name", "")).strip() if xmm else ""
        row["csc_id"] = str(csc[0].get("name", "")).strip() if csc else ""

    return row


def run_ranker(run_names: list[str], out_dir: Path) -> None:
    cfg = load_config()
    out_dir.mkdir(parents=True, exist_ok=True)
    pooled = load_pooled_candidates_v2_clean(run_names, cfg)

    ser_rows = [r for r in pooled if str(r.get("is_serendipitous")).lower() == "true"]
    ont_rows = [r for r in pooled if str(r.get("is_serendipitous")).lower() != "true"]

    ser_clusters = cluster_unique_sky(ser_rows, radius_arcsec=20.0)
    ont_clusters = cluster_unique_sky(ont_rows, radius_arcsec=20.0)
    print(f"Unique sky positions: {len(ser_clusters)} serendipitous, {len(ont_clusters)} on-target", flush=True)

    # Stage A on ALL serendipitous + ALL soft on-target bursts (potential QPEs)
    soft_ont = [c for c in ont_clusters if c["kind"] == "burst" and c["median_energy_kev"] <= 1.25 and c["timescale_s"] >= 100.0]
    print(f"Stage A cross-matching {len(ser_clusters)} serendipitous + {len(soft_ont)} soft on-target positions...", flush=True)

    with ThreadPoolExecutor(max_workers=8) as ex:
        ser_a = list(ex.map(stage_a_catalog_vet, ser_clusters))
        ont_a = list(ex.map(stage_a_catalog_vet, soft_ont))

    # Stage B (polite low-concurrency ESA Gaia DR3) on NEEDS_GAIA_CHECK and GALAXY_HOST
    ser_need_gaia = [r for r in ser_a if r["stage_a_class"] in ("NEEDS_GAIA_CHECK", "GALAXY_HOST")]
    print(f"Stage B polite verified ESA Gaia DR3 check on {len(ser_need_gaia)} serendipitous candidates...", flush=True)

    ser_gaia_done: dict[tuple[float, float], dict] = {}
    with ThreadPoolExecutor(max_workers=2) as ex:
        for i, res in enumerate(ex.map(stage_b_gaia_and_deep_xray, ser_need_gaia), 1):
            ser_gaia_done[(res["ra"], res["dec"])] = res
            if i % 20 == 0 or i == len(ser_need_gaia):
                n_dark = sum(1 for v in ser_gaia_done.values() if v["gaia_class"] == "GAIA_DARK")
                n_host = sum(1 for v in ser_gaia_done.values() if v["gaia_class"] == "GAIA_FAINT_EXTRAGALACTIC_OR_HOST")
                n_fail = sum(1 for v in ser_gaia_done.values() if v["gaia_class"] == "QUERY_FAILED")
                print(f"  [Gaia {i}/{len(ser_need_gaia)}] GAIA_DARK={n_dark} FAINT_HOST={n_host} FAILED={n_fail}", flush=True)

    # Merge back into full serendipitous table
    final_ser: list[dict] = []
    extra_keys = [
        "gaia_status", "gaia_n_10arcsec", "gaia_nearest_id", "gaia_nearest_sep",
        "gaia_nearest_g", "gaia_nearest_bprp", "gaia_nearest_plx_snr", "gaia_nearest_pm",
        "gaia_brightest_g_30", "gaia_class", "xmm_id", "csc_id", "legacy_survey_url",
    ]
    for r in ser_a:
        key = (r["ra"], r["dec"])
        if key in ser_gaia_done:
            final_ser.append(ser_gaia_done[key])
        else:
            rr = dict(r)
            for k in extra_keys:
                rr[k] = ""
            rr["gaia_class"] = "SKIPPED_KNOWN_CLASS"
            final_ser.append(rr)

    def _write_csv(path: Path, data: list[dict]) -> None:
        if not data:
            return
        fields = list(dict.fromkeys(k for row in data for k in row.keys()))
        with path.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(data)
        print(f"Saved {len(data)} rows -> {path}", flush=True)

    _write_csv(out_dir / "all_unique_serendipitous_vetted.csv", final_ser)

    # Highest-priority Gaia-dark & faint-extragalactic-host FXTs / dips!
    def _is_known_trigger_field(r: dict) -> bool:
        nm = str(r.get("obs_name", "")).upper()
        if any(tok in nm for tok in ("GRB", "BURST (", "BURST(", "EP24", "EP25", "EP26", "EP 24", "EP 25", "EP 26")):
            return True
        # Sco X-1 stray-light ring exclusion (RA=244.979, Dec=-15.640, within 2.5 deg)
        if angsep_arcsec(float(r["ra"]), float(r["dec"]), 244.979, -15.640) < 9000.0:
            return True
        return False

    for r in final_ser:
        r["is_trigger_or_scox1_field"] = _is_known_trigger_field(r)

    gaia_dark = [
        r for r in final_ser
        if r["gaia_class"] in ("GAIA_DARK", "GAIA_FAINT_EXTRAGALACTIC_OR_HOST")
        and r["r_med_px"] <= 4.5
    ]
    gaia_dark.sort(
        key=lambda r: (
            not r["is_trigger_or_scox1_field"],
            r["gaia_class"] == "GAIA_DARK",
            r["burst_frac"] >= 0.5,
            r["neg_log10_fap_obs"],
        ),
        reverse=True,
    )
    _write_csv(out_dir / "gaia_dark_extragalactic_fxts.csv", gaia_dark)

    # Quiescent-galaxy QPE candidates (soft nuclear bursts in galaxies or unidentified hosts, excluding known stars/AGN/GRBs)
    qpe_cands = []
    for r in ont_a:
        if r["stage_a_class"] in ("GALAXY_HOST", "NEEDS_GAIA_CHECK"):
            qpe_cands.append(r)
    for r in final_ser:
        if r["kind"] == "burst" and r["median_energy_kev"] <= 1.25 and r["timescale_s"] >= 100.0:
            if r["stage_a_class"] == "GALAXY_HOST" or r["gaia_class"] in ("GAIA_DARK", "GAIA_FAINT_EXTRAGALACTIC_OR_HOST"):
                qpe_cands.append(r)
    qpe_cands.sort(key=lambda r: r["neg_log10_fap_obs"], reverse=True)
    _write_csv(out_dir / "quiescent_galaxy_qpe_candidates.csv", qpe_cands)

    # Print executive summary
    print("\n=== GAIA-DARK & EXTRAGALACTIC-HOST FXT/DIP SURVIVORS ===", flush=True)
    for r in gaia_dark[:30]:
        print(
            f"  {r['best_obsid']} ({r['best_run'][:12]:12s}) {r['kind']:5s} {r['timescale_s']:6.0f}s "
            f"cts={r['counts']:3d}/{r['total_cell_counts']:4d} (bf={r['burst_frac']:.2f}) S={r['neg_log10_fap_obs']:6.2f} "
            f"medE={r['median_energy_kev']:.2f} rmed={r['r_med_px']:.2f} dist={r['dist_to_target_arcsec']:5.0f}\" "
            f"| {r['gaia_class']:14s} | SIMBAD={r['simbad_id']}({r['simbad_otype']}) | 2SXPS={r['sxps_id']} LSXPS={r['lsxps_id']} XMM={r['xmm_id']} CSC={r['csc_id']}",
            flush=True,
        )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--runs",
        nargs="+",
        default=["dev_full_highlat", "val_blind_6000", "holdout_2023_2026", "holdout_2005_2022"],
    )
    ap.add_argument("--out-dir", default="data/xcube/discovery_v2")
    args = ap.parse_args()
    run_ranker(args.runs, REPO_ROOT / args.out_dir)


if __name__ == "__main__":
    main()
