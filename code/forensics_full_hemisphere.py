"""Step 5: Full-Hemisphere 7-Gate Forensics Batch for the Top 7 New Track B Survivors."""
from __future__ import annotations

import io
import json
import math
import re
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

from xcube import REPO_ROOT
from xcube.check_dr2_erass3 import query_erodat_scs
from xcube.erosita_dossier import build_erosita_dossiers
from xcube.erosita_scan import ERODAY_S, ESASS_BAD_FLAG_MASK, fetch_tile_event_file

OUT_DIR = REPO_ROOT / "data/xcube/track_b_erosita_full/forensics"
OUT_DIR.mkdir(parents=True, exist_ok=True)

TARGETS = [
    # (tag, tile_id, cell_ra, cell_dec, mjd_peak, utc_peak)
    ("F2_J123822", "188_117", 189.593655, -25.536747, 58848.27991, "2019-12-31 06:43:03"),
    ("F3_J230453", "347_129", 346.224865, -39.608710, 58986.18097, "2020-05-17 04:20:35"),
    ("F4_J025830", "045_108",  44.627261, -18.373713, 58871.17209, "2020-01-23 04:07:48"),
    ("F5_J123811", "189_099", 189.548443,  -9.952910, 58840.44007, "2019-12-23 10:33:41"),
    ("F6_J142049", "215_117", 215.206472, -26.628038, 58880.33886, "2020-02-01 08:07:57"),
    ("F7_LEDA160567", "234_099", 233.526044,  -9.059405, 58902.16230, "2020-02-23 03:53:42"),
    ("F9_LEDA1033373", "047_096",  46.343485,  -6.393223, 58880.73951, "2020-02-01 17:44:53"),
]


def http_get(url: str, timeout: int = 35) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; AstroResearch/1.0)"})
    ctx = ssl._create_unverified_context()
    with urllib.request.urlopen(req, timeout=timeout, context=ctx) as r:
        return r.read()


def angsep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    d2r = math.pi / 180.0
    dra = (ra2 - ra1) * d2r
    d1, d2 = dec1 * d2r, dec2 * d2r
    a = math.sin((d2 - d1) / 2.0) ** 2 + math.cos(d1) * math.cos(d2) * math.sin(dra / 2.0) ** 2
    return 2.0 * math.asin(min(1.0, math.sqrt(a))) * 206264.806247


def tap_votable(base: str, adql: str, timeout: int = 25) -> list[dict]:
    try:
        params = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": adql})
        raw = http_get(f"{base}?{params}", timeout=timeout)
        if b'value="ERROR"' in raw:
            return []
        tbl = Table.read(io.BytesIO(raw), format="votable", use_names_over_ids=True)
        return [{c: (None if np.ma.is_masked(row[c]) else row[c].item() if hasattr(row[c], "item") else row[c]) for c in tbl.colnames} for row in tbl]
    except Exception:
        return []


def fetch_nersc_tractor(ra: float, dec: float, rad_arcsec: float = 12.0) -> list[dict]:
    ra3 = f"{int(ra):03d}"
    idx_url = f"https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/{ra3}/"
    try:
        html = http_get(idx_url, timeout=25).decode("utf-8", "replace")
    except Exception as e:
        return [{"error": str(e)}]
    bricks = re.findall(r'href="(tractor-(\d{4})([pm])(\d{3})\.fits)"', html)
    scored = []
    for fname, ra_s, sgn, dec_s in bricks:
        bra = int(ra_s) / 10.0
        bdec = (1.0 if sgn == "p" else -1.0) * (int(dec_s) / 10.0)
        d = angsep_arcsec(ra, dec, bra, bdec)
        if d < 1200.0:
            scored.append((d, fname))
    scored.sort()
    if not scored:
        return [{"error": "No DR10 south brick nearby"}]

    tmp_dir = OUT_DIR / "tractor_tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    matches = []
    for _, fname in scored[:2]:
        fp = tmp_dir / fname
        try:
            fp.write_bytes(http_get(idx_url + fname, timeout=45))
            with fits.open(fp, memmap=False) as hdul:
                t = hdul[1].data
                cosd = math.cos(math.radians(dec))
                d_arc = np.hypot((t["ra"] - ra) * 3600.0 * cosd, (t["dec"] - dec) * 3600.0)
                for i in np.flatnonzero(d_arc <= rad_arcsec):
                    row = t[i]
                    def f2m(fl):
                        fl = float(fl)
                        return round(22.5 - 2.5 * math.log10(fl), 2) if fl > 0 else None
                    w1ab, w2ab = f2m(row["flux_w1"]), f2m(row["flux_w2"])
                    g, r, i_m, z = f2m(row["flux_g"]), f2m(row["flux_r"]), f2m(row["flux_i"]), f2m(row["flux_z"])
                    matches.append({
                        "brick": fname,
                        "objid": int(row["objid"]),
                        "type": str(row["type"]).strip(),
                        "sep": round(float(d_arc[i]), 2),
                        "g": g, "r": r, "i": i_m, "z": z,
                        "r_z": round(r - z, 2) if (r is not None and z is not None) else None,
                        "g_r": round(g - r, 2) if (g is not None and r is not None) else None,
                        "W1": round(w1ab - 2.699, 2) if w1ab else None,
                        "W2": round(w2ab - 3.339, 2) if w2ab else None,
                        "shape_r": round(float(row["shape_r"]), 2),
                        "pmra": round(float(row["pmra"]), 1),
                        "pmdec": round(float(row["pmdec"]), 1),
                    })
        except Exception as e:
            matches.append({"error": f"{fname}: {e}"})
        finally:
            if fp.exists():
                fp.unlink()
    shutil.rmtree(tmp_dir, ignore_errors=True)
    good = [m for m in matches if "sep" in m]
    good.sort(key=lambda x: x["sep"])
    return good if good else matches


def make_legacy_cutout(tag: str, ra: float, dec: float, err1: float | None, subtitle: str) -> None:
    size = 200
    pixscale = 0.262
    url = f"https://www.legacysurvey.org/viewer/jpeg-cutout?ra={ra:.6f}&dec={dec:.6f}&size={size}&layer=ls-dr10&pixscale={pixscale}"
    try:
        img = Image.open(io.BytesIO(http_get(url, timeout=25)))
    except Exception as e:
        print(f"  [WARN] cutout failed {tag}: {e}", flush=True)
        return
    fig, ax = plt.subplots(figsize=(5.5, 5.5), dpi=130)
    ax.imshow(img, origin="upper")
    cx, cy = size / 2.0, size / 2.0
    if err1 and err1 > 0:
        ax.add_patch(Circle((cx, cy), err1 / pixscale, fill=False, edgecolor="#22c55e", lw=1.8, label=f"1σ ({err1:.2f}\")"))
        ax.add_patch(Circle((cx, cy), (2.146 * err1) / pixscale, fill=False, edgecolor="#facc15", lw=1.8, ls="--", label=f"90% ({2.146*err1:.2f}\")"))
    ax.add_patch(Circle((cx, cy), 10.0 / pixscale, fill=False, edgecolor="#94a3b8", lw=0.8, ls=":", label="10\""))
    ax.plot(cx, cy, "+", color="#ef4444", ms=9, mew=1.5)
    ax.set_title(f"{tag} | DESI Legacy DR10 (52\"×52\")\n{subtitle}", fontsize=9.2, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8, framealpha=0.8)
    ax.set_xticks([])
    ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(OUT_DIR / f"{tag}_legacy_dr10.png")
    plt.close(fig)


def main() -> None:
    missing_d = [(t[0], t[1], t[2], t[3]) for t in TARGETS if not (OUT_DIR / f"{t[0]}.png").exists()]
    if missing_d:
        print("========== STAGE 1: 4-PANEL eROSITA-DE DR1 DOSSIERS ==========", flush=True)
        build_erosita_dossiers(missing_d, OUT_DIR)

    print("\n========== STAGE 2: EXACT DR1/DR2 + TRACTOR + ARCHIVAL X-RAY/GBM FORENSICS ==========", flush=True)
    heasarc = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
    summary = {}
    for tag, tid, ra0, dec0, mjd, utc in TARGETS:
        print(f"\n>>> TARGET {tag} (tile {tid}, UTC={utc})", flush=True)
        dr1 = query_erodat_scs("DR1_Main", ra0, dec0, sr_deg=25.0 / 3600.0)
        dr2 = query_erodat_scs("DR2_Main", ra0, dec0, sr_deg=25.0 / 3600.0)
        dr1h = query_erodat_scs("DR1_Hard", ra0, dec0, sr_deg=25.0 / 3600.0)
        dr2h = query_erodat_scs("DR2_Hard", ra0, dec0, sr_deg=25.0 / 3600.0)

        # Pick closest DR1 (or DR2 if DR1 absent)
        best = None
        if dr1:
            dr1.sort(key=lambda r: angsep_arcsec(ra0, dec0, float(r["ra"]), float(r["dec"])))
            best = dr1[0]
        elif dr2:
            dr2.sort(key=lambda r: angsep_arcsec(ra0, dec0, float(r["ra"]), float(r["dec"])))
            best = dr2[0]

        cra = float(best["ra"]) if best else ra0
        cdec = float(best["dec"]) if best else dec0
        err1 = float(best["pos_err"]) if (best and best.get("pos_err")) else None

        def brief(r):
            if not r:
                return None
            return {k: r.get(k) for k in ("iauname", "ra", "dec", "pos_err", "det_like_0", "ml_cts_1", "ml_flux_1", "ml_exp_1", "ml_cts_p1", "ml_cts_p2", "ml_cts_p3", "ml_cts_p4", "ext", "flag_opt")}

        b1 = brief(dr1[0]) if dr1 else None
        b2 = brief(dr2[0]) if dr2 else None
        print(f"  DR1_Main: {b1}", flush=True)
        print(f"  DR2_Main: {b2}", flush=True)
        print(f"  DR1_Hard={len(dr1h)} | DR2_Hard={len(dr2h)}", flush=True)
        if err1:
            print(f"  --> Exact astrometry: RA={cra:.6f}, Dec={cdec:+.6f}, 1σ={err1:.2f}\", 90%={2.146*err1:.2f}\"", flush=True)

        # NERSC Legacy DR10 Tractor within 12" of EXACT eROSITA pos!
        tr = fetch_nersc_tractor(cra, cdec, rad_arcsec=12.0)
        print(f"  NERSC Tractor (<12\", {len(tr)} src):", flush=True)
        for s in tr[:6]:
            if "sep" in s and err1:
                s["sig"] = round(s["sep"] / err1, 2)
            print("   ", s, flush=True)

        # Archival Swift/XMM/Chandra + Fermi GBM within ±2 days
        sw = tap_votable(heasarc, f"SELECT TOP 5 obsid, name, start_time, xrt_exposure FROM swiftmastr WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},0.20))=1")
        xm = tap_votable(heasarc, f"SELECT TOP 5 obsid, name, time, duration FROM xmmmaster WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},0.22))=1")
        ch = tap_votable(heasarc, f"SELECT TOP 5 obsid, name, time, exposure FROM chanmaster WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{cra:.6f},{cdec:.6f},0.20))=1")
        gbm = tap_votable(heasarc, f"SELECT name, ra, dec, error_radius, trigger_time, t90 FROM fermigbrst WHERE trigger_time BETWEEN {mjd-2.0:.3f} AND {mjd+2.0:.3f}")
        gbm_near = []
        for g in gbm:
            if g.get("ra") is not None and g.get("dec") is not None:
                sd = angsep_arcsec(cra, cdec, float(g["ra"]), float(g["dec"])) / 3600.0
                dt_h = (float(g["trigger_time"]) - mjd) * 24.0
                if sd <= 25.0:
                    g["sep_deg"] = round(sd, 2)
                    g["dt_hr"] = round(dt_h, 2)
                    gbm_near.append(g)
        print(f"  Archival obs: Swift={len(sw)}, XMM={len(xm)}, Chandra={len(ch)} | GBM(<25°/±2d)={gbm_near}", flush=True)

        # Make exact Legacy DR10 cutout
        iname = (b1["iauname"] if b1 else (b2["iauname"] if b2 else "no eRASS"))
        make_legacy_cutout(tag, cra, cdec, err1, f"{iname} | RA={cra:.5f}, Dec={cdec:+.5f}")

        summary[tag] = {
            "ra": cra, "dec": cdec, "err1": err1, "dr1": b1, "dr2": b2,
            "dr1_hard": len(dr1h), "dr2_hard": len(dr2h), "tractor": tr[:8],
            "swift": sw, "xmm": xm, "chandra": ch, "gbm_near": gbm_near,
        }

    (OUT_DIR / "forensics_full_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print(f"\nSaved full hemisphere forensics -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
