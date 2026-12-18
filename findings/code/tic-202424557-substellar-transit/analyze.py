"""Reproduce the TIC 202424557 transit measurements from public TESS and Gaia data.

    pip install numpy pandas requests astropy pyarrow
    python analyze.py            # writes results.json next to this file

1. Downloads every TESS-SPOC FFI light curve of TIC 202424557 (sectors 1-90) from MAST.
2. Keeps QUALITY == 0 cadences, normalises each sector, removes a 0.75 d running median
   computed with the transits masked.
3. Folds on the published ephemeris and measures the transit depth, odd/even depths,
   the depth at phase 0.5 (secondary eclipse) and the number of transits covered.
4. Reads the star's Gaia DR4 epoch photometry from ESA's public CDN Parquet file and
   reports where the faintest Gaia epochs fall relative to predicted mid-transit.
"""

import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests
from astropy.io import fits

TIC = 202424557
GAIA_ID = 1620957010114103040
PERIOD_D = 6.040745
T0_BTJD = 1687.99121
DUR_D = 1.17 / 24
SPOC = "https://archive.stsci.edu/hlsps/tess-spoc"
GAIA_FILE = ("https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/"
             "region=230/sector_001/EpochPhotometry_230_001_017.parquet")
BTJD_TO_MJD = 2457000.0 - 2400000.5
GAIA_TO_MJD = 55197.0  # Gaia epoch times are BJD(TCB) - 2455197.5


class HTTPRangeFile(io.RawIOBase):
    """Seekable file over HTTP range requests, so pyarrow reads only the needed pages."""

    def __init__(self, url: str):
        self.url, self.pos, self.s = url, 0, requests.Session()
        self.size = int(self.s.head(url, timeout=60).headers["content-length"])

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = 0) -> int:
        self.pos = {0: offset, 1: self.pos + offset, 2: self.size + offset}[whence]
        return self.pos

    def readinto(self, buf) -> int:
        n = min(len(buf), self.size - self.pos)
        if n <= 0:
            return 0
        r = self.s.get(self.url, headers={"Range": f"bytes={self.pos}-{self.pos + n - 1}"},
                       timeout=300)
        r.raise_for_status()
        buf[:n] = r.content
        self.pos += n
        return n


def spoc_url(sector: int) -> str:
    t = f"{TIC:016d}"
    parts = "/".join(t[i:i + 4] for i in range(0, 16, 4))
    return (f"{SPOC}/s{sector:04d}/target/{parts}/"
            f"hlsp_tess-spoc_tess_phot_{t}-s{sector:04d}_tess_v1_lc.fits")


def phase_d(t: np.ndarray) -> np.ndarray:
    """Time from the nearest predicted mid-transit, in days."""
    return (t - T0_BTJD + 0.5 * PERIOD_D) % PERIOD_D - 0.5 * PERIOD_D


def load_tess() -> pd.DataFrame:
    parts = []
    for sector in range(1, 91):
        r = requests.get(spoc_url(sector), timeout=120)
        if r.status_code != 200:
            continue
        with fits.open(io.BytesIO(r.content)) as h:
            d = h[1].data
            ok = (d["QUALITY"] == 0) & np.isfinite(d["PDCSAP_FLUX"]) & np.isfinite(d["TIME"])
            t = np.asarray(d["TIME"][ok], float)
            f = np.asarray(d["PDCSAP_FLUX"][ok], float)
        oot = np.abs(phase_d(t)) > 1.5 * DUR_D
        f = f / np.median(f[oot])
        trend = np.array([np.median(f[oot & (np.abs(t - x) < 0.375)]) for x in t])
        parts.append(pd.DataFrame({"sector": sector, "t": t, "f": f / trend}))
    return pd.concat(parts, ignore_index=True)


def depth(lc: pd.DataFrame, center_d: float = 0.0) -> tuple[float, float]:
    """Mean flux deficit in the central half of the transit window, with its error."""
    ph = phase_d(lc.t.to_numpy() - center_d)
    inn = np.abs(ph) < 0.25 * DUR_D
    out = (np.abs(ph) > 1.5 * DUR_D) & (np.abs(ph) < 6 * DUR_D)
    f = lc.f.to_numpy()
    d = np.median(f[out]) - f[inn].mean()
    err = np.std(f[out]) / np.sqrt(inn.sum())
    return float(d), float(err)


def main() -> None:
    lc = load_tess()
    epoch = np.round((lc.t - T0_BTJD) / PERIOD_D).astype(int)
    in_tr = np.abs(phase_d(lc.t.to_numpy())) < 0.5 * DUR_D
    d_all = depth(lc)
    d_odd = depth(lc[epoch % 2 == 1])
    d_even = depth(lc[epoch % 2 == 0])
    d_sec = depth(lc, center_d=0.5 * PERIOD_D)

    g = pq.read_table(HTTPRangeFile(GAIA_FILE), columns=["source_id", "g_obs_time", "g_mag", "rp_mag"],
                      filters=[("source_id", "=", GAIA_ID)]).to_pandas().dropna(subset=["g_mag"])
    mjd = g.g_obs_time + GAIA_TO_MJD
    btjd = mjd - BTJD_TO_MJD
    g = g.assign(mjd=mjd, dt_h=phase_d(btjd.to_numpy()) * 24,
                 dg=g.g_mag - g.g_mag.median(), drp=g.rp_mag - g.rp_mag.median())
    faint = g.nlargest(6, "dg")[["mjd", "dg", "drp", "dt_h"]].round(3)

    out = {
        "tic": TIC, "gaia_dr3": GAIA_ID, "period_d": PERIOD_D, "t0_btjd": T0_BTJD,
        "sectors": sorted(int(s) for s in lc.sector.unique()),
        "transits_covered": int(len(set(epoch[in_tr]))),
        "depth_central_half": d_all, "depth_odd": d_odd, "depth_even": d_even,
        "depth_phase_0p5": d_sec,
        "gaia_epochs": int(len(g)),
        "gaia_faintest_epochs": faint.astype(object).where(faint.notna(), None).to_dict("records"),
    }
    path = Path(__file__).with_name("results.json")
    path.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
