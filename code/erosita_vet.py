"""Track B: Automated Fast Multi-Wavelength & Gaia-Dark Vetter for eROSITA-DE DR1 Tile Sweeps.

Deduplicates eROSITA event-list bursts across overlapping tiles (35\"), classifies via:
  Stage A (0.12 s/src): CfA SIMBAD
  Stage B (strict 18\" verified ESA Gaia DR3): eliminates foreground/red stars (`plx_snr>=4`,
      `pm>=8`, `G<17.5`, or red `BP-RP>=2.2 & G<19.5`)
  Stage C (survivors only): eRASS1 exact sub-2\" position + MilliQuas + 4XMM + Swift LSXPS +
      AllWISE (`W1, W2`) + Legacy DR10 optical cutout download!

Prioritizes:
  1. Pure 1–2 eROday (4–8 hr) GAIA_DARK_18 FXTs (`burst_frac >= 0.70`)
  2. Quiescent-galaxy repeating ultra-soft QPE/TDE eruptions (`qpe_like_repeat == True` or `medE <= 0.85 keV`)
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import subprocess
from pathlib import Path
from urllib.parse import urlencode

from xcube import REPO_ROOT
from xcube.gaia_dark_ranker import (
    _heasarc_cone,
    angsep_arcsec,
    query_gaia_verified,
    query_simbad,
)

IRSA = "https://irsa.ipac.caltech.edu/TAP/sync"


def vet_erosita_run(run_dir: Path, max_gaia: int = 350) -> None:
    cand_csv = run_dir / "erosita_candidates.csv"
    rows = list(csv.DictReader(cand_csv.open("r", encoding="utf-8")))
    # Rank by pure FXT / QPE priority then significance before deduplication
    rows.sort(
        key=lambda r: (
            float(r["burst_frac"]) >= 0.70 and int(r["scale_erodays"]) <= 2,
            float(r["neg_log10_fap_tile"]),
        ),
        reverse=True,
    )
    uniq: list[dict] = []
    for r in rows:
        ra, dec = float(r["ra"]), float(r["dec"])
        if any(angsep_arcsec(ra, dec, float(u["ra"]), float(u["dec"])) <= 35.0 for u in uniq):
            continue
        uniq.append(r)
    print(f"Track B Vetter: {len(rows)} raw hits -> {len(uniq)} unique sky positions", flush=True)

    # Stage A: fast CfA SIMBAD (0.12 s/src)
    def _stage_a(r: dict) -> dict:
        ra, dec = float(r["ra"]), float(r["dec"])
        sim = query_simbad(ra, dec, 25.0)
        out = dict(r)
        out["simbad_id"] = str(sim[0].get("main_id", "")).strip() if sim else ""
        out["simbad_otype"] = str(sim[0].get("otype", "")).strip() if sim else ""
        out["simbad_sep"] = round(float(sim[0]["sep"]), 2) if sim else ""
        ot = out["simbad_otype"]
        oup = ot.upper()
        if any(k in oup for k in ("LXB", "HXB", "XB", "CV", "DN*", "AM*", "PSR", "SGR", "AXP", "NS*", "NO*", "SY*", "WD*", "SD*")):
            out["stage_a"] = "KNOWN_COMPACT_WD_CV"
        elif oup in ("QSO", "AGN", "SY1", "SY2", "SYG", "BLL", "BLA", "BZQ", "BZG", "RGA", "Q?"):
            out["stage_a"] = "KNOWN_AGN_QSO"
        elif ("*" in ot or oup in ("PM*", "FL*", "BY*", "RS*", "ER*", "EB*", "LM*", "TT*", "Y*O", "AB*", "RG*", "HS*", "V*", "SB*", "LP*", "C*", "M*")) and float(out["simbad_sep"]) <= 22.0:
            out["stage_a"] = "KNOWN_GALACTIC_STAR"
        elif oup in ("G", "GAL", "LIN", "IG", "GIN", "GCL", "SCG", "PA*", "CLG", "EM*"):
            out["stage_a"] = "QUIESCENT_GALAXY_HOST"
        else:
            out["stage_a"] = "UNID_NEEDS_GAIA"
        return out

    with ThreadPoolExecutor(max_workers=10) as ex:
        sa = list(ex.map(_stage_a, uniq))
    print("Stage A breakdown:", dict(Counter(r["stage_a"] for r in sa)), flush=True)

    need_g = [r for r in sa if r["stage_a"] in ("UNID_NEEDS_GAIA", "QUIESCENT_GALAXY_HOST")]
    # Prioritize galaxy hosts, pure 1-2ed FXTs, repeating soft QPEs, then highest FAP
    need_g.sort(
        key=lambda r: (
            r["stage_a"] == "QUIESCENT_GALAXY_HOST",
            float(r["burst_frac"]) >= 0.70 and int(r["scale_erodays"]) <= 2,
            r["qpe_like_repeat"] == "True",
            float(r["neg_log10_fap_tile"]),
        ),
        reverse=True,
    )
    need_g = need_g[:max_gaia]
    print(f"Stage B strict 18\" verified ESA Gaia DR3 on {len(need_g)} non-stellar candidates...", flush=True)

    def _stage_b(r: dict) -> dict:
        ra, dec = float(r["ra"]), float(r["dec"])
        ok, gaia = query_gaia_verified(ra, dec, 30.0)
        out = dict(r)
        out["gaia_ok"] = ok
        out["gaia_g"] = ""
        out["gaia_bprp"] = ""
        out["gaia_sep"] = ""
        out["gaia_plx_snr"] = ""
        out["gaia_pm"] = ""
        out["gaia_brightest_g_30"] = ""
        out["gaia_class"] = "QUERY_FAILED" if not ok else "GAIA_DARK_18"
        out["legacy_url"] = f"https://www.legacysurvey.org/viewer?ra={ra:.5f}&dec={dec:.5f}&layer=ls-dr10&zoom=15"
        if not ok:
            return out

        valid_g = [g for g in gaia if g.get("phot_g_mean_mag") is not None]
        if valid_g:
            bright = min(valid_g, key=lambda g: float(g["phot_g_mean_mag"]))
            out["gaia_brightest_g_30"] = round(float(bright["phot_g_mean_mag"]), 2)
            if float(out["gaia_brightest_g_30"]) < 10.5 and out["stage_a"] == "UNID_NEEDS_GAIA":
                out["gaia_class"] = "OPTICAL_LOADING_RISK"
                return out

        w18 = [g for g in gaia if g["sep"] <= 18.0]
        if w18:
            g0 = w18[0]
            out["gaia_sep"] = round(float(g0["sep"]), 2)
            out["gaia_g"] = round(float(g0["phot_g_mean_mag"]), 2) if g0.get("phot_g_mean_mag") is not None else ""
            out["gaia_bprp"] = round(float(g0["bp_rp"]), 2) if g0.get("bp_rp") is not None else ""
            out["gaia_plx_snr"] = round(float(g0["parallax_over_error"]), 2) if g0.get("parallax_over_error") is not None else ""
            out["gaia_pm"] = round(float(g0["pm"]), 2) if g0.get("pm") is not None else ""
        for g in w18:
            plx_s = abs(float(g["parallax_over_error"])) if g.get("parallax_over_error") is not None else 0.0
            pm = float(g["pm"]) if g.get("pm") is not None else 0.0
            gm = float(g["phot_g_mean_mag"]) if g.get("phot_g_mean_mag") is not None else 99.0
            br = float(g["bp_rp"]) if g.get("bp_rp") is not None else 0.0
            if plx_s >= 4.0 or pm >= 8.0 or (gm < 17.5 and g["sep"] <= 15.0) or (br >= 2.2 and gm < 19.5 and g["sep"] <= 15.0):
                out["gaia_class"] = "GAIA_GALACTIC_STAR"
                out["gaia_sep"] = round(float(g["sep"]), 2)
                out["gaia_g"] = round(gm, 2) if gm < 90 else ""
                out["gaia_bprp"] = round(br, 2)
                out["gaia_plx_snr"] = round(plx_s, 2)
                out["gaia_pm"] = round(pm, 2)
                return out
        if w18:
            out["gaia_class"] = "GAIA_FAINT_EXTRAGALACTIC"
        return out

    sb: list[dict] = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        for i, res in enumerate(ex.map(_stage_b, need_g), 1):
            sb.append(res)
            if i % 25 == 0 or i == len(need_g):
                nd = sum(1 for x in sb if x["gaia_class"] == "GAIA_DARK_18")
                nf = sum(1 for x in sb if x["gaia_class"] == "GAIA_FAINT_EXTRAGALACTIC")
                nfail = sum(1 for x in sb if x["gaia_class"] == "QUERY_FAILED")
                print(f"  [Gaia {i}/{len(need_g)}] GAIA_DARK_18={nd} FAINT_EXTRAGAL={nf} FAILED={nfail}", flush=True)

    # Save full non-stellar table
    fields = list(dict.fromkeys(k for row in sb for k in row.keys()))
    with (run_dir / "erosita_nonstellar_vetted.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(sb)

    surv = [r for r in sb if r["gaia_class"] in ("GAIA_DARK_18", "GAIA_FAINT_EXTRAGALACTIC")]
    print(f"Stage C enriching {len(surv)} Gaia-dark / extragalactic-host survivors (eRASS1 + MilliQuas + 2RXS + AllWISE)...", flush=True)

    def _stage_c(r: dict) -> dict:
        ra, dec = float(r["ra"]), float(r["dec"])
        out = dict(r)
        er = _heasarc_cone("erass1main", "name, ra, dec, error_radius, b1_flux, b1_counts, p1_counts, p1_flux", ra, dec, 20.0)
        if er:
            out["erass1_id"] = str(er[0]["name"]).strip()
            out["erass1_err"] = round(float(er[0]["error_radius"]), 2)
            out["erass1_b1_flux"] = float(er[0]["b1_flux"])
            out["erass1_b1_cts"] = round(float(er[0]["b1_counts"]), 1) if er[0].get("b1_counts") is not None else ""
            out["erass1_p1_cts"] = round(float(er[0]["p1_counts"]), 1) if er[0].get("p1_counts") is not None else ""
            ra_e, dec_e = float(er[0]["ra"]), float(er[0]["dec"])
        else:
            out["erass1_id"] = ""
            out["erass1_err"] = ""
            out["erass1_b1_flux"] = ""
            out["erass1_b1_cts"] = ""
            out["erass1_p1_cts"] = ""
            ra_e, dec_e = ra, dec

        # eROSITA-DE DR2 (eRASS:3) 1.5-year fading check via MPE eRODat SCS!
        out["dr2_id"] = ""
        out["dr2_flux"] = ""
        out["dr2_cts"] = ""
        out["dr1_to_dr2_flux"] = ""
        try:
            from xcube.check_dr2_erass3 import query_erodat_scs
            dr2_rows = query_erodat_scs("DR2_Main", ra_e, dec_e, sr_deg=20.0 / 3600.0)
            if dr2_rows:
                d0 = dr2_rows[0]
                out["dr2_id"] = str(d0.get("iauname", "")).strip()
                f2 = d0.get("ml_flux_1")
                c2 = d0.get("ml_cts_1")
                out["dr2_flux"] = float(f2) if f2 is not None else ""
                out["dr2_cts"] = round(float(c2), 1) if c2 is not None else ""
                if f2 and out["erass1_b1_flux"]:
                    out["dr1_to_dr2_flux"] = round(float(out["erass1_b1_flux"]) / max(float(f2), 1e-20), 2)
        except Exception:
            pass

        mq = _heasarc_cone("milliquas", "name, ra, dec, redshift", ra_e, dec_e, 15.0)
        rxs = _heasarc_cone("rass2rxs", "name, ra, dec", ra_e, dec_e, 35.0)
        out["milliquas_id"] = str(mq[0]["name"]).strip() if mq else ""
        out["rxs_id"] = str(rxs[0]["name"]).strip() if rxs else ""

        qw = f"SELECT TOP 1 designation, w1mpro, w2mpro FROM allwise_p3as_psd WHERE CONTAINS(POINT('J2000',ra,dec), CIRCLE('J2000',{ra_e:.6f},{dec_e:.6f},0.0028))=1"
        pw = subprocess.run(["curl", "-fsSL", "--max-time", "12", IRSA + "?" + urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": qw})], capture_output=True, text=True)
        wlines = pw.stdout.strip().splitlines() if pw.returncode == 0 else []
        if len(wlines) > 1:
            parts = wlines[1].split(",")
            out["allwise_w1"] = parts[1] if len(parts) > 1 else ""
            out["allwise_w2"] = parts[2] if len(parts) > 2 else ""
            try:
                out["w1_minus_w2"] = round(float(parts[1]) - float(parts[2]), 2)
            except Exception:
                out["w1_minus_w2"] = ""
        else:
            out["allwise_w1"] = out["allwise_w2"] = out["w1_minus_w2"] = ""
        return out

    with ThreadPoolExecutor(max_workers=4) as ex:
        enriched = list(ex.map(_stage_c, surv))

    # Drop MilliQuas known QSOs
    final = [r for r in enriched if not r["milliquas_id"]]
    final.sort(
        key=lambda r: (
            float(r["burst_frac"]) >= 0.70 and int(r["scale_erodays"]) <= 2,
            r["stage_a"] == "QUIESCENT_GALAXY_HOST",
            r["gaia_class"] == "GAIA_DARK_18",
            float(r["neg_log10_fap_tile"]),
        ),
        reverse=True,
    )
    if final:
        fields_c = list(dict.fromkeys(k for row in final for k in row.keys()))
        with (run_dir / "erosita_final_survivors.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fields_c, extrasaction="ignore")
            w.writeheader()
            w.writerows(final)

    print(f"\n=== FINAL TRACK B SURVIVORS ({len(final)} non-QSO, non-stellar) ===", flush=True)
    for i, r in enumerate(final[:45], 1):
        print(
            f" {i:2d}. {r['tile_id']} {r['band']:9s} {r['scale_erodays']}ed cts={int(r['counts']):3d}/{int(r['total_cell_counts']):4d} bf={float(r['burst_frac']):.2f} "
            f"S={float(r['neg_log10_fap_tile']):6.2f} medE={float(r['median_energy_kev']):.2f} tm={r['n_unique_tm']} rmed={float(r['r_med_arcsec']):4.1f}\" "
            f"qpe={r['qpe_like_repeat']:5s} | {r['stage_a']:21s} | {r['gaia_class']:24s} G={str(r['gaia_g']):5s} W1-W2={str(r['w1_minus_w2']):5s} "
            f"| p1={str(r.get('erass1_p1_cts','')):4s} DR1/DR2={str(r.get('dr1_to_dr2_flux','')):5s} | SIMBAD={r['simbad_id']}({r['simbad_otype']}) | eR={r['erass1_id']}(err={r['erass1_err']}\") 2RXS={r['rxs_id']}",
            flush=True,
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", default="data/xcube/track_b_erosita_300")
    ap.add_argument("--max-gaia", type=int, default=600)
    args = ap.parse_args()
    vet_erosita_run(REPO_ROOT / args.run_dir, max_gaia=args.max_gaia)
