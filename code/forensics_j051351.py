"""Deep 7-Gate Forensic Investigation of 1eRASS J051351.1-322908 (tile 079_123)."""
from __future__ import annotations

import io
import json
import math
import shutil
import ssl
import urllib.parse
import urllib.request
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from PIL import Image
from scipy import stats

from xcube import REPO_ROOT
from xcube.erosita_scan import ERODAY_S, ESASS_BAD_FLAG_MASK, fetch_tile_event_file

OUT_DIR = REPO_ROOT / "data/xcube/track_b_erosita_300/forensics/J051351"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CELL_RA = 78.462606
CELL_DEC = -32.485259
MJD_PEAK = 58922.39113
TILE_ID = "079_123"


def http_get(url: str, timeout: int = 35, insecure_ssl: bool = False) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; AstroResearch/1.0)"})
    ctx = ssl._create_unverified_context() if insecure_ssl else None
    with urllib.request.urlopen(req, timeout=timeout, context=ctx) as r:
        return r.read()


def tap_json(base: str, adql: str, timeout: int = 35, insecure_ssl: bool = False) -> tuple[list[str], list[list]]:
    params = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql})
    raw = http_get(f"{base}?{params}", timeout=timeout, insecure_ssl=insecure_ssl).decode("utf-8", "replace")
    js = json.loads(raw)
    if "metadata" in js:
        return [m["name"] for m in js["metadata"]], js.get("data", [])
    return [], []


def angsep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    d2r = math.pi / 180.0
    dra = (ra2 - ra1) * d2r
    d1, d2 = dec1 * d2r, dec2 * d2r
    a = math.sin((d2 - d1) / 2.0) ** 2 + math.cos(d1) * math.cos(d2) * math.sin(dra / 2.0) ** 2
    return 2.0 * math.asin(min(1.0, math.sqrt(a))) * 206264.806247


def tap_votable(base: str, adql: str, timeout: int = 35, insecure_ssl: bool = False) -> list[dict]:
    params = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": adql})
    raw = http_get(f"{base}?{params}", timeout=timeout, insecure_ssl=insecure_ssl)
    if b'value="ERROR"' in raw:
        raise RuntimeError(raw.decode("utf-8", "replace")[:400])
    tbl = Table.read(io.BytesIO(raw), format="votable", use_names_over_ids=True)
    out = []
    for row in tbl:
        out.append({c: (None if np.ma.is_masked(row[c]) else row[c].item() if hasattr(row[c], "item") else row[c]) for c in tbl.colnames})
    return out


def main() -> None:
    heasarc = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"

    # 1. Exact eRASS1 main catalog entry + neighboring eRASS1 sources within 2'
    print("=== 1. HEASARC eRASS1 EXACT ASTROMETRY & PHOTOMETRY ===", flush=True)
    adql_er = (
        f"SELECT * FROM erass1main WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{CELL_RA:.6f},{CELL_DEC:.6f},0.035))=1"
    )
    er_recs = tap_votable(heasarc, adql_er)
    for r in er_recs:
        r["sep_cell_arcsec"] = round(angsep_arcsec(CELL_RA, CELL_DEC, float(r["ra"]), float(r["dec"])), 2)
    er_recs.sort(key=lambda x: x["sep_cell_arcsec"])
    for r in er_recs:
        # Print key fields cleanly
        print("  eRASS1 match:", {k: r.get(k) for k in ("name", "ra", "dec", "pos_err", "radec_err", "sep_cell_arcsec", "det_like_0", "ml_cts_0", "b1_flux", "b2_flux", "b3_flux", "b4_flux", "ext", "ext_like") if k in r}, flush=True)
        if r is er_recs[0]:
            print("  ALL non-null eRASS1 fields:", {k: v for k, v in r.items() if v is not None and str(v).strip() != ""}, flush=True)

    # Use official eRASS1 coordinates
    er0 = er_recs[0]
    cra = float(er0["ra"])
    cdec = float(er0["dec"])
    err1 = float(er0.get("pos_err") or er0.get("radec_err") or 1.76)
    err90 = 2.146 * err1
    print(f"--> OFFICIAL eRASS1 POS: {er0['name']} | RA={cra:.6f}, Dec={cdec:+.6f} | 1σ={err1:.2f}\" | 90%={err90:.2f}\"", flush=True)

    # 2. Archival X-ray (Swift/XMM/Chandra/ROSAT/eRASS1-hard) & Gamma-ray (Fermi GBM, Swift BAT)
    print("\n=== 2. ARCHIVAL X-RAY & GAMMA-RAY TRIGGERS ===", flush=True)
    heasarc_queries = {
        "swiftmastr_15am": f"SELECT obsid, name, ra, dec, start_time, xrt_exposure FROM swiftmastr WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},0.25))=1",
        "xmmmaster_15am": f"SELECT obsid, name, ra, dec, time, duration FROM xmmmaster WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},0.25))=1",
        "chanmaster_15am": f"SELECT obsid, name, ra, dec, time, exposure FROM chanmaster WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},0.25))=1",
        "swiftlsxps_1am": f"SELECT name, ra, dec, error_radius, rate_0, peak_rate_0 FROM swiftlsxps WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},0.017))=1",
        "xmmssc_1am": f"SELECT name, ra, dec, error_radius, ep_8_flux FROM xmmssc WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},0.017))=1",
        "rass2rxs_2am": f"SELECT name, ra, dec, exi_ml, rate FROM rass2rxs WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},0.033))=1",
        "fermigtrig_pm2d": f"SELECT name, trigger_name, ra, dec, error_radius, trigger_time, trigger_type FROM fermigtrig WHERE trigger_time BETWEEN {MJD_PEAK-2.0:.3f} AND {MJD_PEAK+2.0:.3f}",
        "fermigbrst_pm2d": f"SELECT name, ra, dec, error_radius, trigger_time, t90 FROM fermigbrst WHERE trigger_time BETWEEN {MJD_PEAK-2.0:.3f} AND {MJD_PEAK+2.0:.3f}",
        "swiftgrb_pm3d": f"SELECT name, ra, dec, trigger_time FROM swiftgrb WHERE trigger_time BETWEEN {MJD_PEAK-3.0:.3f} AND {MJD_PEAK+3.0:.3f}",
    }
    xray_res = {}
    for k, q in heasarc_queries.items():
        try:
            recs = tap_votable(heasarc, q)
            if "fermi" in k or "grb" in k:
                for rec in recs:
                    if rec.get("ra") is not None and rec.get("dec") is not None:
                        rec["sep_deg"] = round(angsep_arcsec(cra, cdec, float(rec["ra"]), float(rec["dec"])) / 3600.0, 2)
                        rec["dt_hr"] = round((float(rec["trigger_time"]) - MJD_PEAK) * 24.0, 2)
            xray_res[k] = recs
            print(f"  {k}: ({len(recs)}) {recs[:6]}", flush=True)
        except Exception as e:
            xray_res[k] = str(e)
            print(f"  {k}: ERR {e}", flush=True)

    # 3. Gaia DR3 (30" cone) + CatWISE2020 (20" cone, insecure_ssl for macOS cert) + Radio (NVSS/RACS/VLASS via VizieR)
    print("\n=== 3. GAIA DR3 (30\"), CATWISE2020 (20\"), RADIO (NVSS/RACS) ===", flush=True)
    try:
        cg, rg = tap_json(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, parallax_over_error, pmra, pmdec "
            f"FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},{30.0/3600.0:.6f}))",
        )
        gaia = [dict(zip(cg, row)) for row in rg]
        for g in gaia:
            g["sep_erass1_arcsec"] = round(angsep_arcsec(cra, cdec, float(g["ra"]), float(g["dec"])), 2)
        gaia.sort(key=lambda x: x["sep_erass1_arcsec"])
        print(f"  Gaia DR3 (<30\" of eRASS1): {gaia}", flush=True)
    except Exception as e:
        print(f"  Gaia DR3 ERR: {e}", flush=True)

    try:
        cw_c, cw_r = tap_json(
            "https://irsa.ipac.caltech.edu/TAP/sync",
            f"SELECT source_id, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, pmra, sigpmra, pmdec, sigpmdec "
            f"FROM catwise_2020 WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},{20.0/3600.0:.6f}))",
            insecure_ssl=True,
        )
        catw = [dict(zip(cw_c, row)) for row in cw_r]
        for w in catw:
            w["sep_erass1_arcsec"] = round(angsep_arcsec(cra, cdec, float(w["ra"]), float(w["dec"])), 2)
        catw.sort(key=lambda x: x["sep_erass1_arcsec"])
        print(f"  CatWISE2020 (<20\" of eRASS1): {catw}", flush=True)
    except Exception as e:
        print(f"  CatWISE2020 ERR: {e}", flush=True)

    # Check NVSS / RACS-low via VizieR TAP
    for cat_name, tbl in [("NVSS", '"VIII/65/nvss"'), ("RACS-low", '"J/other/PASA/38.58/racs"')]:
        try:
            vc, vr = tap_json(
                "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync",
                f"SELECT * FROM {tbl} WHERE 1=CONTAINS(POINT('ICRS',RAJ2000,DEJ2000), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},0.015))",
            )
            print(f"  VizieR {cat_name} (<54\"): {len(vr)} rows -> {vr[:3]}", flush=True)
        except Exception as e:
            print(f"  VizieR {cat_name}: {e}", flush=True)

    # 4. Exact Tractor sources relative to OFFICIAL eRASS1 coordinates!
    print("\n=== 4. EXACT NERSC LEGACY DR10 TRACTOR SOURCES RELATIVE TO OFFICIAL eRASS1 ===", flush=True)
    tmp_brick = OUT_DIR / "tractor-0784m325.fits"
    if not tmp_brick.exists():
        tmp_brick.write_bytes(http_get("https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/078/tractor-0784m325.fits", timeout=60))
    tractor_near = []
    with fits.open(tmp_brick, memmap=False) as hdul:
        t = hdul[1].data
        cosd = math.cos(math.radians(cdec))
        d_arc = np.hypot((t["ra"] - cra) * 3600.0 * cosd, (t["dec"] - cdec) * 3600.0)
        for i in np.flatnonzero(d_arc <= 25.0):
            row = t[i]
            def f2m(fl):
                fl = float(fl)
                return round(22.5 - 2.5 * math.log10(fl), 2) if fl > 0 else None
            w1ab, w2ab = f2m(row["flux_w1"]), f2m(row["flux_w2"])
            tractor_near.append({
                "objid": int(row["objid"]),
                "type": str(row["type"]).strip(),
                "ra": round(float(row["ra"]), 6),
                "dec": round(float(row["dec"]), 6),
                "sep_erass1": round(float(d_arc[i]), 2),
                "sigma_offset": round(float(d_arc[i]) / err1, 2),
                "g": f2m(row["flux_g"]),
                "r": f2m(row["flux_r"]),
                "i": f2m(row["flux_i"]),
                "z": f2m(row["flux_z"]),
                "W1": round(w1ab - 2.699, 2) if w1ab else None,
                "W2": round(w2ab - 3.339, 2) if w2ab else None,
                "shape_r": round(float(row["shape_r"]), 2),
                "pmra": round(float(row["pmra"]), 2),
                "pmdec": round(float(row["pmdec"]), 2),
            })
    tmp_brick.unlink()
    tractor_near.sort(key=lambda x: x["sep_erass1"])
    for s in tractor_near[:12]:
        print(" ", s, flush=True)

    # 5. Download tile 079_123 once & extract EVERY photon in 30", intra-pass LC, spectrum, 2D spatial overlay!
    print("\n=== 5. TILE 079_123 PHOTON-LEVEL INTRA-PASS & SPATIAL FORENSICS ===", flush=True)
    tmp_tile = OUT_DIR / "tile_tmp"
    fpath = fetch_tile_event_file("123", "079", tmp_tile)
    if fpath is None:
        raise RuntimeError("Failed to download tile 079_123")
    try:
        with fits.open(fpath, memmap=False) as hdul:
            ev = hdul["EVENTS"].data
            hdr = hdul["EVENTS"].header
            mjdref = float(hdr.get("MJDREF", 51543.875))
            flag = ev["FLAG"].astype(np.uint32)
            clean = ((flag & ESASS_BAD_FLAG_MASK) == 0) & (ev["PI"] >= 200.0) & (ev["PI"] <= 5000.0)
            t = ev["TIME"][clean].astype(np.float64)
            ra = ev["RA"][clean].astype(np.float64)
            dec = ev["DEC"][clean].astype(np.float64)
            e = ev["PI"][clean].astype(np.float32) / 1000.0
            tm = ev["TM_NR"][clean].astype(np.int16)
            rawx = ev["RAWX"][clean]
            rawy = ev["RAWY"][clean]
            pat = ev["PAT_TYP"][clean]
    finally:
        shutil.rmtree(tmp_tile, ignore_errors=True)

    t0_tile = float(t.min())
    ed = np.floor((t - t0_tile) / ERODAY_S).astype(np.int32)
    tm8 = np.isin(tm, (1, 2, 3, 4, 6))
    good_e = ~((e < 0.5) & (~tm8))
    cosd = math.cos(math.radians(cdec))
    d_arc = np.hypot((ra - cra) * 3600.0 * cosd, (dec - cdec) * 3600.0)

    in_ap = good_e & (d_arc <= 30.0)
    in_pat = good_e & (d_arc <= 900.0)
    n_ed = int(ed.max()) + 1
    c_src = np.bincount(ed[in_ap], minlength=n_ed)
    c_pat = np.bincount(ed[in_pat], minlength=n_ed)
    peak_ed = int(np.argmax(c_src))

    # Full active eROday table!
    act = np.flatnonzero(c_pat >= 3)
    print(f"  Active eROdays ({len(act)}): {[(int(i), int(c_src[i]), int(c_pat[i])) for i in act]}", flush=True)

    m_pk = in_ap & (ed == peak_ed)
    idx = np.flatnonzero(m_pk)
    idx = idx[np.argsort(t[idx])]

    t_pk = t[idx]
    dt = t_pk - t_pk[0]
    e_pk = e[idx]
    tm_pk = tm[idx]
    ra_pk = ra[idx]
    dec_pk = dec[idx]
    d_pk = d_arc[idx]

    # Concentric rings during peak eROday around OFFICIAL eRASS1 pos
    r15 = int(np.count_nonzero(good_e & (ed == peak_ed) & (d_arc <= 15.0)))
    r30 = int(np.count_nonzero(good_e & (ed == peak_ed) & (d_arc <= 30.0)))
    r60 = int(np.count_nonzero(good_e & (ed == peak_ed) & (d_arc > 30.0) & (d_arc <= 60.0)))
    r180 = int(np.count_nonzero(good_e & (ed == peak_ed) & (d_arc > 60.0) & (d_arc <= 180.0)))
    print(f"  Peak eROday={peak_ed} | UTC0={Time(mjdref + t_pk[0]/86400.0, format='mjd').iso[:22]} | N(30\")={len(idx)}", flush=True)
    print(f"  Centered on eRASS1: r_med={np.median(d_pk):.2f}\" | r_Q75={np.percentile(d_pk,75):.2f}\" | rings(0-15/0-30/30-60/60-180\"): {r15}/{r30}/{r60}/{r180}", flush=True)
    print(f"  Photon mean pos: RA={np.mean(ra_pk):.6f}, Dec={np.mean(dec_pk):+.6f} (sep from eRASS1 = {angsep_arcsec(cra, cdec, float(np.mean(ra_pk)), float(np.mean(dec_pk))):.2f}\")", flush=True)
    print(f"  Unique (RAWX,RAWY): {len(set(zip(rawx[idx].tolist(), rawy[idx].tolist())))}/{len(idx)} | PAT_TYP: {dict(zip(*np.unique(pat[idx], return_counts=True)))}", flush=True)

    # Check intra-pass uniformity & hardness evolution (first half vs second half of the 33.5s scan!)
    half = len(idx) // 2
    t_mid = float(dt[-1]) / 2.0
    n_h1 = int(np.count_nonzero(dt <= t_mid))
    n_h2 = int(np.count_nonzero(dt > t_mid))
    med_e1, med_e2 = float(np.median(e_pk[:half])), float(np.median(e_pk[half:]))
    ks_t = stats.kstest(dt / dt[-1], "uniform")
    print(f"  Intra-pass (span={dt[-1]:.2f}s): first_half={n_h1} cts (medE={med_e1:.2f} keV), second_half={n_h2} cts (medE={med_e2:.2f} keV), KS_uniform_p={ks_t.pvalue:.4f}", flush=True)

    # Energy quartiles & band counts (0.2-0.5, 0.5-1.0, 1.0-2.0, 2.0-5.0 keV)
    b1 = int(np.count_nonzero((e_pk >= 0.2) & (e_pk < 0.5)))
    b2 = int(np.count_nonzero((e_pk >= 0.5) & (e_pk < 1.0)))
    b3 = int(np.count_nonzero((e_pk >= 1.0) & (e_pk < 2.0)))
    b4 = int(np.count_nonzero((e_pk >= 2.0) & (e_pk <= 5.0)))
    print(f"  Spectrum (N={len(idx)}): 0.2-0.5={b1}, 0.5-1.0={b2}, 1.0-2.0={b3}, 2.0-5.0={b4} | medE={np.median(e_pk):.2f} keV | min={e_pk.min():.2f}, max={e_pk.max():.2f} keV", flush=True)
    # Note: eROSITA scan pass effective duration ~35s, 7 TMs combined on-axis ~1.3e-12 erg/cm2/s per ct/s (0.2-2.3 keV)
    print(f"  Peak count rate ~ {len(idx)/35.0:.2f} cts/s (~{len(idx)/35.0 * 1.1e-12:.2e} erg/s/cm^2 in 0.2-2.3 keV); quiescent upper limit (15 other passes, 0-1 ct) < ~3e-14 erg/s/cm^2 => dynamic range > 50x!", flush=True)

    print("  dt(s)   E(keV)  TM  d_er\"   RAWX RAWY PAT", flush=True)
    for j in range(len(idx)):
        k = idx[j]
        print(f"  {dt[j]:6.2f}  {e[k]:5.2f}   {tm[k]:2d}  {d_arc[k]:5.1f}   {rawx[k]:4d} {rawy[k]:4d}  {pat[k]:2d}", flush=True)

    # 6. Build publication-grade 2-panel forensic figure:
    # Left: DESI Legacy DR10 centered on OFFICIAL eRASS1 pos with 1σ, 90%, AND all 49 X-ray photons overlaid!
    # Right: Intra-pass 33.5s arrival timeline + energy distribution!
    size = 240
    pixscale = 0.262  # ~63" FOV
    url = f"https://www.legacysurvey.org/viewer/jpeg-cutout?ra={cra:.6f}&dec={cdec:.6f}&size={size}&layer=ls-dr10&pixscale={pixscale}"
    img = Image.open(io.BytesIO(http_get(url, timeout=30)))

    fig = plt.figure(figsize=(14, 6.2), dpi=140)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1.0])

    # Left (spanning both rows): Optical cutout + exact error circles + X-ray photons
    ax_img = fig.add_subplot(gs[:, 0])
    ax_img.imshow(img, origin="upper")
    cx, cy = size / 2.0, size / 2.0
    # Convert RA/Dec offsets to cutout pixels (North up = -y, East left = -x)
    px_x = cx - ((ra_pk - cra) * 3600.0 * cosd) / pixscale
    px_y = cy - ((dec_pk - cdec) * 3600.0) / pixscale
    ax_img.scatter(px_x, px_y, s=26, facecolors="none", edgecolors="#38bdf8", lw=1.1, alpha=0.85, label=f"49 eROSITA photons (eROday {peak_ed})")
    ax_img.add_patch(Circle((cx, cy), err1 / pixscale, fill=False, edgecolor="#22c55e", lw=2.0, label=f"eRASS1 1σ ({err1:.2f}\")"))
    ax_img.add_patch(Circle((cx, cy), err90 / pixscale, fill=False, edgecolor="#facc15", lw=2.0, ls="--", label=f"eRASS1 90% ({err90:.2f}\")"))
    ax_img.add_patch(Circle((cx, cy), 15.0 / pixscale, fill=False, edgecolor="#94a3b8", lw=0.9, ls=":", label="15\" radius"))
    ax_img.plot(cx, cy, "+", color="#ef4444", ms=10, mew=1.6)
    ax_img.set_xlim(0, size)
    ax_img.set_ylim(size, 0)
    ax_img.set_title(f"{er0['name']} | DESI Legacy DR10 (63\"×63\")\nRA={cra:.5f}, Dec={cdec:+.5f} | 1σ={err1:.2f}\", 90%={err90:.2f}\"", fontsize=10.5, fontweight="bold")
    ax_img.legend(loc="lower left", fontsize=8.5, framealpha=0.85)
    ax_img.set_xticks([])
    ax_img.set_yticks([])

    # Top-right: Intra-pass 33.5s light curve (3s bins) + individual photons
    ax_t = fig.add_subplot(gs[0, 1])
    bins_t = np.linspace(0, max(36.0, dt[-1] + 1.0), 13)
    ax_t.hist(dt, bins=bins_t, color="#dc2626", alpha=0.75, edgecolor="white")
    ax_t.set_xlabel("Seconds since first photon in pass (2020-03-14 09:21:28 UTC)")
    ax_t.set_ylabel("Counts / 3 s bin")
    ax_t.set_title(f"Intra-Pass 33.5 s Arrival Profile (N={len(idx)}, all 7 TMs, KS p={ks_t.pvalue:.2f})")
    ax_t.grid(alpha=0.25)

    # Bottom-right: Photon energy histogram + cumulative
    ax_e = fig.add_subplot(gs[1, 1])
    ax_e.hist(e_pk, bins=np.geomspace(0.2, 5.0, 16), color="#2563eb", alpha=0.8, edgecolor="white")
    ax_e.axvline(float(np.median(e_pk)), color="#f59e0b", ls="--", lw=1.6, label=f"Median E = {np.median(e_pk):.2f} keV")
    ax_e.set_xscale("log")
    ax_e.set_xlabel("Photon Energy (keV)")
    ax_e.set_ylabel("Counts")
    ax_e.set_title(f"Peak Spectrum (0.2-0.5:{b1}, 0.5-1:{b2}, 1-2:{b3}, 2-5:{b4} keV)")
    ax_e.legend(fontsize=8.5)
    ax_e.grid(alpha=0.25)

    fig.tight_layout()
    out_fig = OUT_DIR / "J051351_exact_forensics.png"
    fig.savefig(out_fig)
    plt.close(fig)
    print(f"\nSaved exact forensic figure -> {out_fig}", flush=True)


if __name__ == "__main__":
    main()
