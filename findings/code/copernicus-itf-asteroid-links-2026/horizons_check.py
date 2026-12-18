"""Compare a linkage's tracklets with JPL Horizons' prediction for a catalogued body.

Usage: uv run python hunts/asteroids/horizons_check.py LINK "DESIGNATION" [LINK "DESIGNATION" ...]

For each tracklet of LINK (data/asteroids/link_obs.parquet), asks Horizons for the body's
astrometric RA/Dec and 3-sigma uncertainty from the tracklet's station at its first
observation, and prints the offset in arcsec and in units of the 3-sigma ellipse axes. An
identification needs every tracklet inside 3 sigma, and the offsets should not drift between
nights faster than the uncertainty allows.
"""

import sys
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]


def horizons(desig: str, stn: str, mjds: list[float]) -> list[tuple[float, ...]]:
    q = {
        "format": "text",
        "COMMAND": f"'DES={desig};'",
        "OBJ_DATA": "NO",
        "EPHEM_TYPE": "OBSERVER",
        "CENTER": f"'{stn}@399'",
        "TIME_TYPE": "UT",
        "TLIST": " ".join(f"'{m + 2400000.5:.6f}'" for m in mjds),
        "QUANTITIES": "'1,9,36'",
        "ANG_FORMAT": "DEG",
        "EXTRA_PREC": "YES",
    }
    url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)
    with urllib.request.urlopen(url, timeout=120) as r:
        text = r.read().decode()
    if "$$SOE" not in text:
        raise RuntimeError(text[-600:])
    rows = []
    for line in text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines():
        p = line.split()
        nums = []
        for x in p[2:]:  # a solar/lunar presence flag may precede RA
            try:
                nums.append(float(x))
            except ValueError:
                continue
        sig = [float(x) if x != "n.a." else float("nan") for x in p[-2:]]
        rows.append((nums[0], nums[1], sig[0], sig[1]))
    return rows


def check(link: str, desig: str) -> None:
    obs = pd.read_parquet(ROOT / "data/asteroids/link_obs.parquet")
    first = obs[obs.link == link].sort_values("mjd").drop_duplicates("trksub")
    print(f"{link} vs {desig}")
    for stn, g in first.groupby("stn"):
        for (ra, dec, s_ra, s_dec), r in zip(
            horizons(desig, stn, list(g.mjd)), g.itertuples(), strict=True
        ):
            d_ra = ((r.ra_deg - ra + 180) % 360 - 180) * np.cos(np.radians(dec)) * 3600
            d_dec = (r.dec_deg - dec) * 3600
            print(
                f'  {r.trksub} {stn} {r.mjd:.4f} V~{r.mag}  dRA {d_ra:+8.1f}" dDec {d_dec:+8.1f}"'
                f'  3sig ({s_ra:.1f}", {s_dec:.1f}")  in-units ({d_ra / max(s_ra, 0.1):+.2f},'
                f" {d_dec / max(s_dec, 0.1):+.2f})"
            )


if __name__ == "__main__":
    args = sys.argv[1:]
    for k in range(0, len(args), 2):
        check(args[k], args[k + 1])
