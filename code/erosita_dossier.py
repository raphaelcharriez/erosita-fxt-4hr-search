"""Track B: 4-Panel eROSITA-DE DR1 Forensic Dossier (Light Curve, E-t, 7-TM PSF, Pass Profile).

Downloads a single tile on demand (auto-cleaned), extracts all clean photons within 30\"
(and 60\"-180\" annulus background), computes exact 4-hour eROday light curve, intra-pass
photon arrival timeline, energy distribution, 7-telescope coincidence breakdown, and checks
whether a candidate is a real compact transient / QPE or a stray-light / scan-edge artifact.
"""
from __future__ import annotations

import shutil
from pathlib import Path

from astropy.io import fits
from astropy.time import Time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from xcube import REPO_ROOT
from xcube.erosita_scan import ERODAY_S, ESASS_BAD_FLAG_MASK, PX_SCALE_ARCSEC, fetch_tile_event_file
from xcube.gaia_dark_ranker import angsep_arcsec


def build_erosita_dossiers(targets: list[tuple[str, str, float, float]], out_dir: Path) -> None:
    """targets: list of (tag, tile_id 'RRR_DDD', ra, dec)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp_root = REPO_ROOT / "data/xcube/erosita_dossier_tmp"

    # Group by tile so each tile is downloaded only once
    by_tile: dict[str, list[tuple[str, float, float]]] = {}
    for tag, tid, ra, dec in targets:
        by_tile.setdefault(tid, []).append((tag, ra, dec))

    for tid, items in by_tile.items():
        ra_dir, dec_dir = tid.split("_")
        t_tmp = tmp_root / tid
        try:
            fpath = fetch_tile_event_file(dec_dir, ra_dir, t_tmp)
            if fpath is None:
                print(f"[ERR] Could not fetch tile {tid}", flush=True)
                continue
            with fits.open(fpath, memmap=False) as hdul:
                ev = hdul["EVENTS"].data
                hdr = hdul["EVENTS"].header
                mjdref = float(hdr.get("MJDREF", 51543.875))
                flag = ev["FLAG"].astype(np.uint32)
                clean = ((flag & ESASS_BAD_FLAG_MASK) == 0) & (ev["PI"] >= 200.0) & (ev["PI"] <= 5000.0) & ((np.abs(ev["RA"]) + np.abs(ev["DEC"])) > 0.1)
                t = ev["TIME"][clean].astype(np.float64)
                ra = ev["RA"][clean].astype(np.float64)
                dec = ev["DEC"][clean].astype(np.float64)
                x = ev["X"][clean].astype(np.float64)
                y = ev["Y"][clean].astype(np.float64)
                e = (ev["PI"][clean].astype(np.float32)) / 1000.0
                tm = ev["TM_NR"][clean].astype(np.int16)

            t0 = float(t.min())
            ed = np.floor((t - t0) / ERODAY_S).astype(np.int32)
            n_ed = int(ed.max()) + 1
            tm8 = np.isin(tm, (1, 2, 3, 4, 6))
            # Filter out TM5/7 below 0.5 keV
            good_e = ~((e < 0.5) & (~tm8))

            for tag, tra, tdec in items:
                # Angular distance in arcsec (fast small-angle near target)
                cosd = np.cos(np.deg2rad(tdec))
                d_arc = np.hypot((ra - tra) * 3600.0 * cosd, (dec - tdec) * 3600.0)
                in_ap = good_e & (d_arc <= 30.0)
                in_ann = good_e & (d_arc >= 60.0) & (d_arc <= 180.0)
                in_patch = good_e & (d_arc <= 900.0)

                n_tot = int(np.count_nonzero(in_ap))
                if n_tot == 0:
                    print(f"[WARN] {tag}: 0 photons in 30\"", flush=True)
                    continue

                # Per-eROday counts for source, scaled annulus bg, and patch exposure proxy
                c_src = np.bincount(ed[in_ap], minlength=n_ed)
                c_ann = np.bincount(ed[in_ann], minlength=n_ed) / 32.0  # area(30") / area(60"-180")
                c_pat = np.bincount(ed[in_patch], minlength=n_ed)

                # Active eROdays where the 15' patch was actually scanned by eROSITA!
                act = np.flatnonzero(c_pat >= 3)
                peak_ed = int(np.argmax(c_src))
                peak_c = int(c_src[peak_ed])

                # Print photon-level forensic summary!
                ed_mjd = mjdref + (t0 + act * ERODAY_S) / 86400.0
                peak_mjd = mjdref + (t0 + peak_ed * ERODAY_S) / 86400.0
                peak_utc = Time(peak_mjd, format="mjd").iso[:19]

                # Active eROday counts summary (all eROdays with >=3 photons in 30")
                hi_eds = [(int(ei), int(c_src[ei]), round(float(c_ann[ei]), 2)) for ei in act if c_src[ei] >= 3]
                tm_peak = {int(k): int(np.count_nonzero(in_ap & (ed == peak_ed) & (tm == k))) for k in range(1, 8)}
                tm_all = {int(k): int(np.count_nonzero(in_ap & (tm == k))) for k in range(1, 8)}
                e_ap = e[in_ap]
                r_ap = d_arc[in_ap]
                # Check if peak eROday photons arrived in a single ~40s pass or multiple
                t_pk = np.sort(t[in_ap & (ed == peak_ed)])
                dt_span_pk = float(t_pk[-1] - t_pk[0]) if len(t_pk) > 1 else 0.0

                print(f"\n================ DOSSIER: {tag} ({tra:.5f}, {tdec:+.5f}) [tile {tid}] ================", flush=True)
                print(f"  Total clean ph (30\"): {n_tot} | Active scan eROdays: {len(act)} (eROdays {act.min()}..{act.max()})", flush=True)
                print(f"  Peak eROday={peak_ed} ({peak_utc} UTC): {peak_c} cts (ann_bg={c_ann[peak_ed]:.2f}, dt_span={dt_span_pk:.1f}s)", flush=True)
                print(f"  Energy (all): med={np.median(e_ap):.2f} keV, Q10-Q90={np.percentile(e_ap,[10,90]).round(2)}, frac<0.8keV={np.mean(e_ap<0.8):.2f}", flush=True)
                print(f"  PSF r_med={np.median(r_ap):.1f}\" | TM(peak)={tm_peak} | TM(all)={tm_all}", flush=True)
                print(f"  eROdays with >=3 cts ({len(hi_eds)}): {hi_eds[:25]}", flush=True)

                # Check inter-peak spacing if multiple peaks (QPE periodicity test!)
                # Find local peaks >= max(4, 0.35 * peak_c) separated by at least 2 eROdays
                peaks_ed = [int(ei) for ei in act if c_src[ei] >= max(4, int(0.35 * peak_c))]
                if len(peaks_ed) >= 2:
                    diffs_hr = np.diff(peaks_ed) * 4.0
                    print(f"  Peak eROdays (>={max(4,int(0.35*peak_c))} cts): {peaks_ed[:20]} | Δt (hr): {diffs_hr[:19].tolist()}", flush=True)

                # --- Build 4-Panel Figure ---
                fig, axes = plt.subplots(2, 2, figsize=(13, 9), dpi=130)
                fig.suptitle(f"{tag} | tile {tid} | RA={tra:.5f}, Dec={tdec:+.5f} | tot={n_tot} ph, peak={peak_c} ph/eROday ({peak_utc} UTC)", fontsize=11, fontweight="bold")

                # Panel 1: Full eROday Light Curve (only over active scan window!)
                ax = axes[0, 0]
                t_days = (act - act[0]) * (4.0 / 24.0)
                ax.step(t_days, c_src[act], where="mid", color="#1d4ed8", lw=1.4, label="Source (30\")")
                ax.step(t_days, c_ann[act], where="mid", color="#94a3b8", lw=1.0, alpha=0.8, label="Scaled annulus bg")
                ax.set_xlabel("Days since first tile scan (4-hr eROday bins)")
                ax.set_ylabel("Counts / eROday")
                ax.set_title(f"Full 4-hr Cadence Light Curve ({len(act)} active eROdays)")
                ax.legend(fontsize=8)
                ax.grid(alpha=0.25)

                # Panel 2: Zoom around peak (+/- 15 eROdays = +/- 2.5 days)
                ax = axes[0, 1]
                z_mask = (act >= peak_ed - 15) & (act <= peak_ed + 15)
                z_ed = act[z_mask]
                ax.bar((z_ed - peak_ed) * 4.0, c_src[z_ed], width=3.2, color="#dc2626", alpha=0.8, label="Source (30\")")
                ax.plot((z_ed - peak_ed) * 4.0, c_ann[z_ed], "k--", lw=1.0, label="Annulus bg")
                ax.set_xlabel("Hours relative to peak eROday")
                ax.set_ylabel("Counts / 4-hr eROday")
                ax.set_title(f"Zoom ±60 hr around Peak (eROday {peak_ed}, dt_span={dt_span_pk:.0f}s)")
                ax.legend(fontsize=8)
                ax.grid(alpha=0.25)

                # Panel 3: Photon Energy vs eROday
                ax = axes[1, 0]
                ax.scatter((ed[in_ap] - act[0]) * (4.0 / 24.0), e_ap, c=tm[in_ap], cmap="tab10", vmin=1, vmax=7, s=22, alpha=0.85)
                ax.axhline(0.5, color="gray", ls=":", lw=0.8)
                ax.axhline(1.0, color="gray", ls="--", lw=0.8)
                ax.set_yscale("log")
                ax.set_ylim(0.18, 5.5)
                ax.set_xlabel("Days since first scan")
                ax.set_ylabel("Photon Energy (keV)")
                ax.set_title(f"Photon E–t (medE={np.median(e_ap):.2f} keV, <0.8keV={np.mean(e_ap<0.8)*100:.0f}%)")
                ax.grid(alpha=0.25)

                # Panel 4: Radial PSF + 7-TM Bar Chart
                ax = axes[1, 1]
                tms = np.arange(1, 8)
                vals_all = [tm_all[k] for k in tms]
                vals_pk = [tm_peak[k] for k in tms]
                ax.bar(tms - 0.18, vals_all, width=0.35, color="#0ea5e9", label=f"All eROdays (N={n_tot})")
                ax.bar(tms + 0.18, vals_pk, width=0.35, color="#f97316", label=f"Peak eROday (N={peak_c})")
                ax.set_xticks(tms)
                ax.set_xticklabels([f"TM{k}" for k in tms])
                ax.set_ylabel("Photon counts")
                ax.set_title(f"7-Telescope Coincidence (r_med={np.median(r_ap):.1f}\")")
                ax.legend(fontsize=8)
                ax.grid(axis="y", alpha=0.25)

                fig.tight_layout()
                out_png = out_dir / f"{tag}.png"
                fig.savefig(out_png)
                plt.close(fig)
                print(f"  Saved dossier -> {out_png}", flush=True)
        finally:
            if t_tmp.exists():
                shutil.rmtree(t_tmp, ignore_errors=True)


if __name__ == "__main__":
    targets = [
        ("E1_ESO118-37", "066_150", 70.57481, -60.24226),
        ("E2_LEDA371722", "066_150", 66.57032, -59.39138),
        ("E4_FXT_2ed", "095_162", 87.56390, -71.78712),
        ("E5_FXT_1ed", "098_147", 101.57087, -58.77890),
        ("E6_DARK_qpe", "071_147", 73.36625, -55.84837),
        ("E7_DARK_qpe", "071_147", 66.48303, -57.18862),
        ("E8_DARK_6ed", "071_147", 75.20664, -57.26821),
    ]
    build_erosita_dossiers(targets, REPO_ROOT / "data/xcube/track_b_erosita/dossiers")
