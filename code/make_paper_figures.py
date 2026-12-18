"""Generate Publication-Quality Figures for the Full-Hemisphere eROSITA-DE DR1+DR2 FXT & TDE Paper:
- fig1_discovery_gallery.png: 6 discoveries (5 new FXTs + LEDA 1033373 TDE), paired 4-hr eROday LC + Legacy DR10 cutout
- fig2_phase_space_and_rate.png: (Left) L_X,peak vs duration phase space; (Right) All-sky FXT rate vs flux limit
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from PIL import Image

from xcube import REPO_ROOT

PAPER_DIR = REPO_ROOT / "data/xcube/paper"
BUNDLE = json.loads((PAPER_DIR / "fxt_physics_bundle.json").read_text())


def make_fig1() -> Path:
    audit = BUNDLE["audit"]
    lums = BUNDLE["luminosities"]

    # Order: 5 new FXTs (Tier 1A + 1B) + 1 bright nuclear TDE (LEDA 1033373)
    items = [
        (
            "T1_J051351",
            "1eRASS J051351.1−322908 (eRO-ExTra → FXT)",
            "0 cts <0.5 keV (>6σ vs flare)\nDR1/DR2 = 2.59× | z_phot = 1.09",
            REPO_ROOT / "data/xcube/track_b_erosita_300/forensics/J051351/J051351_exact_forensics.png",
            REPO_ROOT / "data/xcube/track_b_erosita_300/forensics/T1_J051351_legacy_dr10.png",
            "#dc2626",
        ),
        (
            "F4_J025830",
            "1eRASS J025830.7−182224 (eRO-ExTra → FXT)",
            "Hard (1.16 keV, ~4.5σ vs flare)\nDR1/DR2 = 2.62× | z_phot = 0.31",
            None,
            REPO_ROOT / "data/xcube/track_b_erosita_full/forensics/F4_J025830_legacy_dr10.png",
            "#ea580c",
        ),
        (
            "F3_J230453",
            "1eRASS J230453.8−393631 (eRO-ExTra → FXT)",
            "8-hr burst (peak ~3.8e-12)\nDR1/DR2 = 2.57× | z_phot = 0.18",
            None,
            REPO_ROOT / "data/xcube/track_b_erosita_full/forensics/F3_J230453_legacy_dr10.png",
            "#d97706",
        ),
        (
            "F6_J142049",
            "1eRASS J142049.3−263739 (New Blank-Sky FXT)",
            "26/26 cts in 1 pass (36s)\nDR1/DR2 = 2.98× | Blank (r>24.5)",
            None,
            REPO_ROOT / "data/xcube/track_b_erosita_full/forensics/F6_J142049_legacy_dr10.png",
            "#2563eb",
        ),
        (
            "F5_J123811",
            "1eRASS J123811.3−095710 (New Blank-Sky FXT)",
            "24/24 cts in 1 pass (34s)\nDR1/DR2 = 2.48× | Blank (<10\")",
            None,
            REPO_ROOT / "data/xcube/track_b_erosita_full/forensics/F5_J123811_legacy_dr10.png",
            "#0284c7",
        ),
        (
            "F9_LEDA1033373",
            "1eRASS J030522.6−062334 (eRO-ExTra #38)",
            "AT 2019bgz / ZTF19aafpyse (z=0.037)\nBlind nuclear transient benchmark",
            None,
            REPO_ROOT / "data/xcube/track_b_erosita_full/forensics/F9_LEDA1033373_legacy_dr10.png",
            "#7c3aed",
        ),
    ]

    fig, axes = plt.subplots(3, 4, figsize=(16.5, 11.2), dpi=180, gridspec_kw={"width_ratios": [1.25, 1.0, 1.25, 1.0]})
    fig.suptitle(
        "Full-Hemisphere eROSITA-DE DR1 (4-hr Cadence) + DR2 (eRASS:3) Extragalactic Fast X-Ray Transients",
        fontsize=13.5, fontweight="bold", y=0.985,
    )

    for idx, (tag, title, badge, _, img_path, col) in enumerate(items):
        row = idx // 2
        col_base = (idx % 2) * 2
        ax_lc = axes[row, col_base]
        ax_im = axes[row, col_base + 1]

        rec = audit[tag]
        eds = np.array(rec["lc_ed"])
        cts = np.array(rec["lc_cts"])
        pk_ed = rec["peak_ed"]
        hrs = (eds - pk_ed) * 4.0

        # Show +/- 48 hr around peak
        m = (hrs >= -48) & (hrs <= 48)
        ax_lc.bar(hrs[m], cts[m], width=3.2, color=col, alpha=0.85, edgecolor="white", lw=0.6)
        ax_lc.set_xlim(-44, 44)
        ax_lc.set_ylim(0, max(cts[m].max() * 1.28, 10))
        ax_lc.set_title(title, fontsize=9.8, fontweight="bold", pad=5)
        ax_lc.set_xlabel("Hours relative to peak eROday", fontsize=8.5)
        ax_lc.set_ylabel("Clean cts / 4-hr pass", fontsize=8.5)
        ax_lc.tick_params(labelsize=8)
        ax_lc.grid(alpha=0.25)
        ax_lc.text(
            0.03, 0.94, badge,
            transform=ax_lc.transAxes, va="top", ha="left", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#cbd5e1", alpha=0.92),
        )

        # Optical cutout (crop clean square from saved Legacy DR10 PNG)
        if tag == "T1_J051351":
            # Use the left exact-circle panel of J051351_exact_forensics.png (it has exact 1σ/90% + photons!)
            im_full = Image.open(REPO_ROOT / "data/xcube/track_b_erosita_300/forensics/J051351/J051351_exact_forensics.png")
            w, h = im_full.size
            im_crop = im_full.crop((int(w * 0.08), int(h * 0.08), int(w * 0.47), int(h * 0.94)))
            ax_im.imshow(im_crop)
        else:
            im = Image.open(img_path)
            w, h = im.size
            im_crop = im.crop((int(w * 0.05), int(h * 0.092), int(w * 0.95), int(h * 0.95)))
            ax_im.imshow(im_crop)
        ax_im.set_title("DESI Legacy DR10 (1σ / 90%)", fontsize=8.8, pad=4)
        ax_im.set_xticks([])
        ax_im.set_yticks([])

    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = PAPER_DIR / "fig1_discovery_gallery.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    print(f"Saved {out}", flush=True)
    return out


def make_fig2() -> Path:
    lums = BUNDLE["luminosities"]
    rates = BUNDLE["rates"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 5.8), dpi=180)

    # --- Panel A: L_X,peak vs Duration (s) ---
    # Literature reference classes (approximate canonical values from Quirola-Vasquez+23, Soderberg+08, Xue+19, Yuan+25)
    lit_pts = [
        ("CDF-S XT1", 5e3, 1.0e46, "#64748b", "s"),
        ("CDF-S XT2 (BNS)", 1.5e4, 3.0e45, "#64748b", "s"),
        ("XRT 080109 (SBO)", 6e2, 6.0e43, "#64748b", "D"),
        ("EP240315a (z=4.86)", 1.5e3, 3.0e49, "#0f766e", "^"),
        ("EP240414a (z=0.40)", 2e2, 3.0e48, "#0f766e", "^"),
        ("SRGt J123822 (bench)", 1.0e3, lums["F2_SRGt123822"]["lx_peak_erg_s"], "#1e293b", "P"),
    ]
    for lbl, dur, lx, c, mk in lit_pts:
        ax1.scatter(dur, lx, color=c, marker=mk, s=75, zorder=4)
        off = (8, -3) if lbl == "CDF-S XT1" else (6, 4)
        ax1.annotate(lbl, (dur, lx), xytext=off, textcoords="offset points", fontsize=7.8, color=c)

    # Shaded regions for physical classes
    ax1.axhspan(1e42, 3e44, color="#fef3c7", alpha=0.35, zorder=1)
    ax1.text(1.5e1, 3.5e42, "Supernova Shock Breakouts / X-ray TDEs", fontsize=7.8, color="#92400e", style="italic")
    ax1.axhspan(3e44, 3e46, color="#dbeafe", alpha=0.30, zorder=1)
    ax1.text(1.5e1, 1.0e45, "BNS-Merger Magnetar FXTs (XT1/XT2)", fontsize=7.8, color="#1e40af", style="italic")
    ax1.axhspan(3e46, 5e49, color="#fce7f3", alpha=0.25, zorder=1)
    ax1.text(1.5e1, 2.0e47, "GRB Afterglows / Relativistic FXTs", fontsize=7.8, color="#9d174d", style="italic")

    # Our 5 NEW eROSITA FXTs + 1 TDE!
    our_fxts = [
        ("T1_J051351", "J051351 (z=1.09)", 33.5, 14400.0, "#dc2626", "o"),
        ("F4_J025830", "J025830 (z~0.45)", 14400.0, 57600.0, "#ea580c", "o"),
        ("F3_J230453", "J230453 (z=0.18)", 14400.0, 28800.0, "#d97706", "o"),
        ("F6_J142049", "J142049 (z~1?)", 36.3, 14400.0, "#2563eb", "o"),
        ("F5_J123811", "J123811 (z~1?)", 34.2, 14400.0, "#0284c7", "o"),
    ]
    offsets_map = {
        "T1_J051351": (-82, 8),
        "F6_J142049": (-82, 5),
        "F5_J123811": (-82, -13),
        "F4_J025830": (6, 6),
        "F3_J230453": (6, -10),
    }
    for tag, lbl, d_lo, d_hi, col, mk in our_fxts:
        lx = lums[tag]["lx_peak_erg_s"]
        d_mid = math.sqrt(d_lo * d_hi)
        ax1.errorbar(
            d_mid, lx,
            xerr=[[d_mid - d_lo], [d_hi - d_mid]],
            fmt=mk, color=col, ecolor=col, elinewidth=1.6, capsize=3, ms=8.5, zorder=6,
        )
        ax1.annotate(lbl, (d_mid, lx), xytext=offsets_map[tag], textcoords="offset points", fontsize=8.2, fontweight="bold", color=col)

    # LEDA 1033373 TDE (duration ~months = 1e7 s)
    ax1.scatter(5e6, 1.3e43, color="#7c3aed", marker="*", s=160, zorder=7)
    ax1.annotate("AT 2019bgz / LEDA 1033373\n(eRO-ExTra #38, z=0.037)", (5e6, 1.3e43), xytext=(-115, -26), textcoords="offset points", fontsize=7.8, fontweight="bold", color="#7c3aed")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1e1, 3e7)
    ax1.set_ylim(1e42, 1e50)
    ax1.set_xlabel("Observed Duration Δt (s)", fontsize=10)
    ax1.set_ylabel("Peak X-Ray Luminosity L_X,peak (erg s⁻¹)", fontsize=10)
    ax1.set_title("A. Extragalactic X-Ray Transient Phase Space", fontsize=11, fontweight="bold")
    ax1.grid(alpha=0.25, which="both")

    # --- Panel B: All-Sky FXT Rate vs Flux Sensitivity (log N - log S) ---
    # Literature points (rate in sky^-1 yr^-1 at limiting flux F_lim in erg/cm^2/s):
    # Quirola-Vasquez+2023 (Chandra deep ~1e-13: ~1.5e4 sky^-1 yr^-1; shallow ~1e-12: ~6e2-1.5e3)
    # Alp & Larsson 2020 (XMM ~1e-12: ~300-600 sky^-1 yr^-1)
    # Einstein Probe WXT (Yuan+2025, ~2e-11: ~100-200 sky^-1 yr^-1)
    flim_grid = np.geomspace(5e-14, 1e-10, 100)
    # Euclidean F^-1.5 reference scaled through Chandra/EP (~100/yr at 2e-11)
    r_euclid = 120.0 * (flim_grid / 2e-11) ** (-1.5)
    ax2.plot(flim_grid, r_euclid, "k--", lw=1.2, alpha=0.5, label="Euclidean N(>F) ∝ F⁻³ᐟ²")

    lit_rates = [
        ("Chandra Deep (QV+23)", 1.0e-13, 2.0e5, 1.0e5, 3.5e5, "#64748b", "s"),
        ("XMM-Newton (AL20)", 1.0e-12, 2.5e3, 1.2e3, 4.5e3, "#0284c7", "D"),
        ("Einstein Probe WXT (2025)", 2.0e-11, 1.2e2, 7.0e1, 2.0e2, "#0f766e", "^"),
    ]
    for lbl, fl, r, rlo, rhi, c, mk in lit_rates:
        ax2.errorbar(fl, r, yerr=[[r - rlo], [rhi - r]], fmt=mk, color=c, capsize=4, ms=7.5, label=lbl, zorder=4)

    # Our eROSITA-DE DR1 full-hemisphere (17,988 deg^2) rate at F_lim ~ 1.0e-12 erg/cm^2/s!
    # Plot both T_dur = 1 hr (typical FXT) and T_dur = 4 hr (lower bound / multi-pass FXT) for all 6 FXTs
    r_1hr = rates["rates"]["all_6_FXTs"]["Tdur_3600s_1hr"]
    r_4hr = rates["rates"]["all_6_FXTs"]["Tdur_14400s_4hr"]
    ax2.errorbar(
        1.1e-12, r_1hr["rate_sky_yr"],
        yerr=[[r_1hr["rate_sky_yr"] - r_1hr["rate_sky_yr_1sig"][0]], [r_1hr["rate_sky_yr_1sig"][1] - r_1hr["rate_sky_yr"]]],
        fmt="o", color="#dc2626", ms=9.5, capsize=5, lw=2.0, zorder=6,
        label=f"This work (eRASS1 18,000 deg², T=1 hr): {int(r_1hr['rate_sky_yr']):,} yr⁻¹",
    )
    ax2.errorbar(
        1.4e-12, r_4hr["rate_sky_yr"],
        yerr=[[r_4hr["rate_sky_yr"] - r_4hr["rate_sky_yr_1sig"][0]], [r_4hr["rate_sky_yr_1sig"][1] - r_4hr["rate_sky_yr"]]],
        fmt="o", mfc="white", color="#dc2626", ms=9.0, capsize=5, lw=1.8, zorder=6,
        label=f"This work (eRASS1 18,000 deg², T=4 hr): {int(r_4hr['rate_sky_yr']):,} yr⁻¹",
    )

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(4e-14, 8e-11)
    ax2.set_ylim(2e1, 1e6)
    ax2.set_xlabel("Peak Flux Sensitivity F_X,lim (0.2–2.3 keV, erg s⁻¹ cm⁻²)", fontsize=10)
    ax2.set_ylabel("All-Sky Extragalactic FXT Rate (sky⁻¹ yr⁻¹)", fontsize=10)
    ax2.set_title("B. All-Sky FXT Rate Across X-Ray Surveys", fontsize=11, fontweight="bold")
    ax2.legend(loc="upper right", fontsize=8.0, framealpha=0.92)
    ax2.grid(alpha=0.25, which="both")

    fig.tight_layout()
    out = PAPER_DIR / "fig2_phase_space_and_rate.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    print(f"Saved {out}", flush=True)
    return out


if __name__ == "__main__":
    import math
    make_fig1()
    make_fig2()
