"""Query MPE eRODat DR2 (eRASS:3) & DR1 (eRASS1) Simple Cone Search API for our top discoveries."""
from __future__ import annotations

import io
import urllib.parse
import urllib.request
from astropy.table import Table
import numpy as np

TARGETS = [
    ("1eRASS J051351.1-322908 (FXT)", 78.46302535, -32.48561967),
    ("ESO 118-37 / 1eRASS J044218.3-601433", 70.57658, -60.24251),
]

CATALOGS = ["DR1_Main", "DR2_Main", "DR1_Hard", "DR2_Hard"]


def query_erodat_scs(cat: str, ra: float, dec: float, sr_deg: float = 0.008) -> list[dict]:
    url = "https://erosita.mpe.mpg.de/erodat/catalogue/SCS?" + urllib.parse.urlencode({
        "CAT": cat,
        "RA": f"{ra:.6f}",
        "DEC": f"{dec:.6f}",
        "SR": f"{sr_deg:.5f}",
        "VERB": "3",
    })
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; AstroResearch/1.0)"})
    with urllib.request.urlopen(req, timeout=30) as r:
        raw = r.read()
    tbl = Table.read(io.BytesIO(raw), format="votable", use_names_over_ids=True)
    out = []
    for row in tbl:
        d = {c: (None if np.ma.is_masked(row[c]) else row[c].item() if hasattr(row[c], "item") else row[c]) for c in tbl.colnames}
        out.append(d)
    return out


def main() -> None:
    keys_interest = [
        "iauname", "detuid", "ra", "dec", "pos_err", "radec_err",
        "det_like_0", "ml_cts_0", "ml_cts_err_0", "ml_rate_0", "ml_flux_0", "ml_exp_0",
        "det_like_1", "ml_cts_1", "ml_cts_err_1", "ml_rate_1", "ml_flux_1", "ml_flux_err_1", "ml_exp_1", "ml_bkg_1",
        "det_like_p1", "ml_cts_p1", "ml_flux_p1",
        "det_like_p2", "ml_cts_p2", "ml_flux_p2",
        "det_like_p3", "ml_cts_p3", "ml_flux_p3",
        "det_like_p4", "ml_cts_p4", "ml_flux_p4",
        "ext", "ext_like", "mjd_min", "mjd_max", "uid_dr1", "uid_hard", "uid_5xmm", "uid_csc", "uid_2rxs",
        "flag_sp_opt", "var_flag", "n_surveys",
    ]
    for label, ra, dec in TARGETS:
        print(f"\n==================== {label} (RA={ra:.6f}, Dec={dec:+.6f}) ====================", flush=True)
        for cat in CATALOGS:
            try:
                rows = query_erodat_scs(cat, ra, dec, sr_deg=0.008)
                print(f"  [{cat}] {len(rows)} match(es) within 29\":", flush=True)
                for r in rows[:2]:
                    sub = {k: r[k] for k in keys_interest if k in r and r[k] is not None}
                    # Also print any column with 'var', 'flux', 'cts', 'exp', 'like' we didn't list
                    extra = {k: r[k] for k in r if any(t in k.lower() for t in ("var", "flux_1", "cts_1", "exp_1", "like_0", "cts_0", "rate_1")) and k not in sub and r[k] is not None}
                    sub.update(extra)
                    print("   ", sub, flush=True)
            except Exception as e:
                print(f"  [{cat}] ERR: {e}", flush=True)


if __name__ == "__main__":
    main()
