"""Joint-fit every screened (linkage, catalogued body) pair to find lost asteroids among the links.

Usage: uv run python hunts/asteroids/identify_fit.py [MAX_SEP_DEG] [WORKERS] [TIMEOUT_S]

A fit that times out is not cached, so a rerun repeats it. Hopeless joint fits of wrong pairs are
what time out (most fits take about a second), so a 15 s timeout should lose few identifications.

Takes pairs from data/asteroids/identify.parquet within MAX_SEP_DEG (default 0.3) of the
two-body prediction, downloads each body's MPC astrometry (cached in data/asteroids/mpcobs/),
and fits the body alone and the body plus the linkage with fo_run (checkpointed, so a killed
run resumes). Writes data/asteroids/identify_fit.parquet with both fits. A pair is an
identification when the joint fit uses every linkage observation (n_used - body_used equals the
linkage's count) at rms < 0.35"; confirm each with joint_fit.py, which adds the decoy control.
"""

import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from fit_links import itf_lines
from fo_run import fit, relabel

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "data/asteroids/mpcobs"


def mpc_obs(desig: str) -> list[str]:
    path = CACHE / f"{desig.replace(' ', '_')}.txt"
    if not path.exists():
        body = json.dumps({"desigs": [desig], "output_format": ["OBS80"]})
        out = subprocess.run(
            [
                "curl",
                "-s",
                "--max-time",
                "120",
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
            check=False,
        ).stdout
        try:
            text = json.loads(out)[0]["OBS80"]
        except (ValueError, KeyError, IndexError, TypeError):
            return []
        path.write_text(text)
    return [ln + "\n" for ln in path.read_text().splitlines() if len(ln) >= 80]


def main(max_sep: float, workers: int, timeout: float) -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    pairs = pd.read_parquet(ROOT / "data/asteroids/identify.parquet")
    pairs = pairs[pairs.sep_deg < max_sep].drop_duplicates(["link", "body"])
    pairs = pairs.reset_index(drop=True)
    obs = pd.read_parquet(ROOT / "data/asteroids/link_obs.parquet")
    lines = itf_lines(set(obs.trksub[obs.link.isin(pairs.link)]))
    trk = {
        lk: [x for t in g.trksub.unique() for x in lines.get(t, [])]
        for lk, g in obs[obs.link.isin(pairs.link)].groupby("link")
    }
    with ThreadPoolExecutor(4) as ex:
        known = dict(zip(pairs.body.unique(), ex.map(mpc_obs, pairs.body.unique()), strict=True))
    objs = {}
    for k, r in pairs.iterrows():
        if not known[r.body]:
            continue
        objs[f"B{k:05d}"] = relabel(known[r.body], f"B{k:05d}")
        objs[f"J{k:05d}"] = relabel(known[r.body], f"J{k:05d}") + relabel(trk[r.link], f"J{k:05d}")
    print(len(pairs), "pairs,", len(objs) // 2, "with MPC astrometry", flush=True)
    res = fit(objs, workers, batch=1, tag="if", timeout=timeout).set_index("name")
    print(len(objs) - res.index.isin(list(objs)).sum(), "fits timed out or failed", flush=True)
    pairs["n_body"] = [len(known[b]) for b in pairs.body]
    pairs["n_link"] = pairs.link.map({lk: len(v) for lk, v in trk.items()})
    for pre, tag in (("B", "body"), ("J", "joint")):
        names = [f"{pre}{k:05d}" for k in pairs.index]
        for col in ("n_used", "n_obs", "rms", "a", "e", "i"):
            pairs[f"{tag}_{col}"] = res[col].reindex(names).to_numpy()
    pairs["ident"] = (pairs.joint_n_used - pairs.body_n_used == pairs.n_link) & (
        pairs.joint_rms < 0.35
    )
    pairs.to_parquet(ROOT / "data/asteroids/identify_fit.parquet")
    print(int(pairs.ident.sum()), "identifications")
    cols = [
        "link",
        "body",
        "U",
        "arc",
        "n_body",
        "n_link",
        "body_rms",
        "joint_n_used",
        "joint_n_obs",
        "joint_rms",
    ]
    print(pairs[pairs.ident][cols].to_string())


if __name__ == "__main__":
    a = sys.argv[1:]
    main(
        float(a[0]) if a else 0.3,
        int(a[1]) if len(a) > 1 else 2,
        float(a[2]) if len(a) > 2 else 60,
    )
