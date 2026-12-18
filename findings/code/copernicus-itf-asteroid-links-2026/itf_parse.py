"""Parse the MPC Isolated Tracklet File (80-column MPC format) into a parquet table.

Usage: uv run python hunts/asteroids/itf_parse.py ITF_TXT_GZ OUT_PARQUET

One row per observation: trksub, station, mjd (UTC), ra/dec (deg), mag, band, note2.
Satellite/roving second lines (note2 in 'sSvV' second line) are dropped with their first line,
since their parallax needs the second line; they are a tiny fraction of the file.
"""

import gzip
import sys

import numpy as np
import pandas as pd


def mjd_from(y: np.ndarray, m: np.ndarray, d: np.ndarray) -> np.ndarray:
    # Fliegel–Van Flandern via JD at 0h, vectorised.
    a = (14 - m) // 12
    yy = y + 4800 - a
    mm = m + 12 * a - 3
    jdn = d.astype(int) + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - yy // 100 + yy // 400 - 32045
    return jdn - 2400001 + (d - d.astype(int))


def main(src: str, dst: str) -> None:
    rows = []
    with gzip.open(src, "rt", errors="replace") as f:
        for line in f:
            if len(line) < 80:
                continue
            note2 = line[14]
            if note2 in "sSvVrR" or not line[15:19].isdigit():
                continue
            rows.append(
                (
                    line[5:12].strip(),
                    line[77:80],
                    line[14],
                    line[15:32],
                    line[32:44],
                    line[44:56],
                    line[65:70],
                    line[70],
                )
            )
    df = pd.DataFrame(rows, columns=["trksub", "stn", "note2", "date", "ra", "dec", "mag", "band"])
    y = df.date.str[0:4].astype(int).to_numpy()
    m = df.date.str[5:7].astype(int).to_numpy()
    d = df.date.str[8:].astype(float).to_numpy()
    df["mjd"] = mjd_from(y, m, d)
    ra = df.ra.str.split(expand=True).astype(float)
    df["ra_deg"] = 15 * (ra[0] + ra[1] / 60 + ra[2] / 3600)
    sgn = np.where(df.dec.str.strip().str[0] == "-", -1.0, 1.0)
    dec = df.dec.str.replace("+", "").str.replace("-", "").str.split(expand=True).astype(float)
    df["dec_deg"] = sgn * (dec[0] + dec[1] / 60 + dec[2] / 3600)
    df["mag"] = pd.to_numeric(df.mag, errors="coerce")
    df = df.drop(columns=["date", "ra", "dec"])
    df.to_parquet(dst)
    print(len(df), "observations,", df.trksub.nunique(), "trksubs")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
