"""Re-derive the key numbers of both candidates from public archives.

    pip install numpy pandas requests
    python verify.py        # writes verify.json next to this file

For each Gaia DR4 source: astrometry and photometry from the Gaia archive, whether
Gaia DR3 had a parallax for it, and the 2MASS PSC and CatWISE2020 counterparts at
their own epochs (Gaia position moved with the DR4 proper motion), which tests that
the motion holds over ~18 years and gives the infrared colours.
"""

import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
IDS = (6307088967993441280, 2385829907449050368)
GAIA_EPOCH = 2017.5  # Gaia DR4 reference epoch
CATWISE_EPOCH = 2015.4


def tap(url: str, adql: str) -> pd.DataFrame:
    r = requests.post(url, timeout=180, data={"REQUEST": "doQuery", "LANG": "ADQL",
                                              "FORMAT": "csv", "QUERY": adql})
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))


def moved(ra: float, dec: float, pmra: float, pmdec: float, epoch: float) -> tuple[float, float]:
    """Position at `epoch` (yr) from the DR4 position and proper motion (mas/yr)."""
    dt = epoch - GAIA_EPOCH
    return (ra + pmra * dt / 3.6e6 / np.cos(np.radians(dec)), dec + pmdec * dt / 3.6e6)


def nearest(url: str, table: str, cols: str, ra: float, dec: float) -> pd.Series | None:
    df = tap(url, f"SELECT {cols}, ra, dec FROM {table} WHERE "
                  f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{10 / 3600}))=1")
    if df.empty:
        return None
    sep = np.hypot((df.ra - ra) * np.cos(np.radians(dec)), df.dec - dec) * 3600
    return df.assign(sep_arcsec=sep).sort_values("sep_arcsec").iloc[0]


def main() -> None:
    ids = ",".join(map(str, IDS))
    g4 = tap(GAIA_TAP, "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, ruwe, "
                       "visibility_periods_used, ipd_frac_multi_peak, phot_g_mean_mag, "
                       f"phot_rp_mean_mag FROM gaiadr4.gaia_source WHERE source_id IN ({ids})")
    out = []
    for s in g4.itertuples():  # iterrows would upcast 19-digit source_ids to float
        dr3 = tap(GAIA_TAP, "SELECT source_id, parallax, astrometric_params_solved FROM "
                            "gaiadr3.gaia_source WHERE CONTAINS(POINT('ICRS',ra,dec),"
                            f"CIRCLE('ICRS',{s.ra},{s.dec},{3 / 3600}))=1")
        tm_epoch = 2000.0  # refined below from the 2MASS observation date
        ra0, de0 = moved(s.ra, s.dec, s.pmra, s.pmdec, tm_epoch)
        tm = nearest(IRSA_TAP, "fp_psc", "designation, j_m, k_m, jdate", ra0, de0)
        if tm is not None:
            tm_epoch = 2000.0 + (tm.jdate - 2451544.5) / 365.25
            ra0, de0 = moved(s.ra, s.dec, s.pmra, s.pmdec, tm_epoch)
            tm = nearest(IRSA_TAP, "fp_psc", "designation, j_m, k_m, jdate", ra0, de0)
        cra, cde = moved(s.ra, s.dec, s.pmra, s.pmdec, CATWISE_EPOCH)
        cw = nearest(IRSA_TAP, "catwise_2020", "source_name, w1mpro, w2mpro, pmra, pmdec", cra, cde)
        m_g = s.phot_g_mean_mag + 5 * np.log10(s.parallax / 100)
        row = {
            "gaia_dr4": int(s.source_id), "parallax_mas": round(s.parallax, 2),
            "parallax_error_mas": round(s.parallax_error, 2),
            "distance_pc": round(1000 / s.parallax, 1),
            "pm_mas_yr": [round(s.pmra, 1), round(s.pmdec, 1)], "ruwe": round(s.ruwe, 3),
            "visibility_periods_used": int(s.visibility_periods_used),
            "G": round(s.phot_g_mean_mag, 3), "M_G": round(m_g, 2),
            "G_minus_RP": round(s.phot_g_mean_mag - s.phot_rp_mean_mag, 2),
            "dr3_matches": dr3.to_dict("records"),
        }
        if tm is not None:
            row["2mass"] = {"name": tm.designation, "epoch": round(tm_epoch, 2),
                            "sep_arcsec_motion_corrected": round(tm.sep_arcsec, 2),
                            "J": tm.j_m, "J_minus_Ks": round(tm.j_m - tm.k_m, 2),
                            "G_minus_J": round(s.phot_g_mean_mag - tm.j_m, 2),
                            "M_J": round(tm.j_m + 5 * np.log10(s.parallax / 100), 2)}
        if cw is not None:
            row["catwise2020"] = {"name": cw.source_name,
                                  "sep_arcsec_at_2015.4": round(cw.sep_arcsec, 2),
                                  "W1_minus_W2": round(cw.w1mpro - cw.w2mpro, 2),
                                  "pm_mas_yr": [round(cw.pmra * 1000, 1), round(cw.pmdec * 1000, 1)]}
        out.append(row)
    path = Path(__file__).with_name("verify.json")
    path.write_text(json.dumps(out, indent=1, default=str))
    print(path.read_text())


if __name__ == "__main__":
    main()
