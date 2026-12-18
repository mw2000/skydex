"""Test whether a linkage is a catalogued (usually lost) asteroid by fitting them jointly.

Usage: uv run python hunts/asteroids/joint_fit.py LINK "DESIG" ["DESIG" ...]

Downloads each designation's observations from the MPC observations API, fits them together with
LINK's ITF tracklets in find_orb, and accepts when every observation is used at rms < 0.35".
With several designations it also fits them all together (an identification of designations).
Control: the designations' observations are fitted with every other linkage whose mean time is
within 45 days of LINK's; a sound identification passes only for LINK.
"""

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from fit_links import itf_lines
from fo_run import fit, relabel

ROOT = Path(__file__).resolve().parents[2]


def mpc_obs(desig: str) -> list[str]:
    body = json.dumps({"desigs": [desig], "output_format": ["OBS80"]})
    out = subprocess.run(
        [
            "curl",
            "-s",
            "-X",
            "GET",
            "-H",
            "Content-Type: application/json",
            "-d",
            body,
            "https://data.minorplanetcenter.net/api/get-obs",
        ],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    return [ln + "\n" for ln in json.loads(out)[0]["OBS80"].splitlines()]


def main(link: str, desigs: list[str]) -> None:
    obs = pd.read_parquet(ROOT / "data/asteroids/link_obs.parquet")
    t = obs.groupby("link").mjd.mean()
    others = t[(t - t[link]).abs() < 45].index.tolist()
    lines = itf_lines(set(obs.trksub[obs.link.isin(others)]))
    trk = {
        lk: [x for s in obs.trksub[obs.link == lk].unique() for x in lines.get(s, [])]
        for lk in others
    }
    known = {d: mpc_obs(d) for d in desigs}
    objs, info = {}, {}
    if len(desigs) > 1:
        objs["IDN0"] = [x for d in desigs for x in relabel(known[d], "IDN0")]
        objs["IDL0"] = relabel(objs["IDN0"], "IDL0") + relabel(trk[link], "IDL0")
        info |= {"IDN0": ("+".join(desigs), "-"), "IDL0": ("+".join(desigs), link)}
    for k, d in enumerate(desigs):
        for j, lk in enumerate(others):
            nm = f"D{k}{j:04d}"
            objs[nm] = relabel(known[d], nm) + relabel(trk[lk], nm)
            info[nm] = (d, lk)
    res = fit(objs, 3, 1, tag="jf", timeout=60)
    res["desig"] = res.name.map(lambda n: info[n][0])
    res["link"] = res.name.map(lambda n: info[n][1])
    res["ok"] = (res.n_used == res.n_obs) & (res.name.map(lambda n: len(objs[n])) == res.n_obs)
    res["ok"] &= res.rms < 0.35
    print(res[res.name.str.startswith("ID")][["desig", "link", "n_obs", "rms", "a", "e", "i"]])
    for d in desigs:
        r = res[res.desig == d]
        dec = r[r.link != link]
        print(
            f"{d}: with {link} {'PASS' if r[r.link == link].ok.any() else 'fail'}; "
            f"decoys passing {int(dec.ok.sum())} of {len(dec)}"
        )


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
