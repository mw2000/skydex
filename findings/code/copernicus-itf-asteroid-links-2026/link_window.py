"""Link ITF tracklets inside one time window with heliolinc (make_tracklets_new,
heliolinc_danby, link_refine_Herget_univar from github.com/lsst-dm/heliolinc2).

Usage: uv run python hunts/asteroids/link_window.py START_MJD DAYS [HYPOFILE]

Reads data/asteroids/itf.parquet, writes data/asteroids/runs/<start>_<days>/ with the
refined linkages (LRHsum.csv, LRHclust2det.csv) and the paired detections they index.
Station 705 (SDSS Stripe 82) is dropped: most of its ITF rows have RA mirrored about 0h
(Skydex mpc-itf-stripe82-ra-reflection).
"""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HL = Path(os.environ.get("HELIOLINC", "/tmp/mo/tools/heliolinc2"))
ROOT = Path(__file__).resolve().parents[2]
CLUSTRAD = os.environ.get("CLUSTRAD", "100000")  # km at 1 au geocentric
# CONTROL=1 shifts night k of the window by 4k deg in RA, a different offset every night,
# which breaks every real multi-night link but keeps the tracklets. (An earlier version cycled
# -4, 0, +4 deg, so objects seen on nights 3 apart kept their link: 37 of its 39 "false" links.)
# CONTROL=2 reverses each tracklet's motion about its mean position, keeping every
# position and the sky density but making real objects' nights inconsistent.
CONTROL = os.environ.get("CONTROL", "")
SUFFIX = f"_ctl{CONTROL}" if CONTROL else ""


def run(cmd: list[str], cwd: Path, log: str) -> None:
    with open(cwd / log, "w") as f:
        subprocess.run(cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, check=True)


def main(start: float, days: float, hypo: str) -> None:
    out = (
        ROOT
        / "data/asteroids/runs"
        / f"{start:.0f}_{days:.0f}_{Path(hypo).name}_{CLUSTRAD}{SUFFIX}"
    )
    out.mkdir(parents=True, exist_ok=True)
    if (out / "LRHsum.csv").exists():
        return
    d = pd.read_parquet(
        ROOT / "data/asteroids/itf.parquet",
        filters=[("mjd", ">=", start), ("mjd", "<", start + days), ("stn", "!=", "705")],
    )
    codes = {ln[:3] for ln in (ROOT / "data/asteroids/ObsCodes.txt").read_text().splitlines()[1:]}
    d = d[d.stn.isin(codes)].sort_values(["mjd", "stn"])
    d["band"] = d.band.str.strip().replace("", "V")
    d["mag"] = d.mag.fillna(21.0)
    if CONTROL == "2":
        for col in ("ra_deg", "dec_deg"):
            mean = d.groupby("trksub")[col].transform("mean")
            d[col] = 2 * mean - d[col]
        d["ra_deg"] %= 360
    if CONTROL == "1":
        night = ((d.mjd - start) // 1).astype(int)
        cosd = np.maximum(np.cos(np.radians(d.dec_deg)), 0.2)
        d["ra_deg"] = (d.ra_deg + 4.0 * night / cosd) % 360
    d[["trksub", "mjd", "ra_deg", "dec_deg", "mag", "band", "stn"]].to_csv(
        out / "dets.csv", index=False, float_format="%.7f"
    )
    (out / "colformat.txt").write_text(
        "IDCOL 1\nMJDCOL 2\nRACOL 3\nDECCOL 4\nMAGCOL 5\nBANDCOL 6\nOBSCODECOL 7\n"
    )
    earth = str(HL / "tests/Earth1day2020s_02a.csv")
    obs = str(ROOT / "data/asteroids/ObsCodes.txt")  # MPC ObsCodes.html, ground sites only
    run(
        [
            str(HL / "src/make_tracklets_new"),
            "-dets",
            "dets.csv",
            "-outim",
            "im.txt",
            "-pairdets",
            "pairdet.csv",
            "-tracklets",
            "trk.csv",
            "-trk2det",
            "t2d.csv",
            "-colformat",
            "colformat.txt",
            "-imrad",
            "2.0",
            "-maxtime",
            "2.0",
            "-maxGCR",
            "1.0",
            "-maxvel",
            "2.0",
            "-minarc",
            "1.0",
            "-forcerun",
            "-earth",
            earth,
            "-obscode",
            obs,
        ],
        out,
        "mt.log",
    )
    mjd = f"{start + days / 2:.2f}"
    run(
        [
            str(HL / "src/heliolinc_danby"),
            "-imgs",
            "im.txt",
            "-pairdets",
            "pairdet.csv",
            "-tracklets",
            "trk.csv",
            "-trk2det",
            "t2d.csv",
            "-mjd",
            mjd,
            "-obspos",
            earth,
            "-heliodist",
            hypo,
            "-outsum",
            "sum.csv",
            "-clust2det",
            "c2d.csv",
            "-clustrad",
            CLUSTRAD,
        ],
        out,
        "hl.log",
    )
    (out / "lflist").write_text("sum.csv c2d.csv\n")
    run(
        [
            str(HL / "src/link_refine_Herget_univar"),
            "-imgs",
            "im.txt",
            "-pairdet",
            "pairdet.csv",
            "-lflist",
            "lflist",
            "-mjd",
            mjd,
            "-outsum",
            "LRHsum.csv",
            "-clust2det",
            "LRHclust2det.csv",
        ],
        out,
        "lr.log",
    )
    for f in ("sum.csv", "c2d.csv", "t2d.csv", "trk.csv"):
        (out / f).unlink(missing_ok=True)
    n = len((out / "LRHsum.csv").read_text().splitlines()) - 1
    print(out.name, len(d), "dets ->", n, "refined linkages")


if __name__ == "__main__":
    hypo = sys.argv[3] if len(sys.argv) > 3 else str(HL / "tests/heliohypo_mb02")
    main(float(sys.argv[1]), float(sys.argv[2]), hypo)
