"""Join single-apparition linkages from different oppositions into multi-opposition objects.

Usage: uv run python hunts/asteroids/crosslink.py [WORKERS] [--control]

Pairs linkages from data/asteroids/links_fit.parquet (find_orb fits of each 3-night link) that
are at least 150 days apart, whose well-determined elements agree (|da| < 0.2 au, |di| < 1.5 deg,
|dnode| < 6 deg unless i < 2 deg) and whose mean longitudes agree once A's is carried to B's
time (within 10 deg plus 1.5 x 8% x n x dt, the drift a 3-night arc's error in a allows).
A 3-night arc fixes e and peri poorly, so a D criterion rejects true pairs: on 51 pairs of real
3-night arcs of three numbered asteroids, D < 0.15 kept 59% and these cuts keep all 51.
Each pair is fitted jointly with find_orb; a pair is linked when every observation is used and
the rms is below 0.35" (true pairs up to 6.5 years apart pass this; some 10 years apart do not).
Linked pairs that share a linkage are merged and the merged groups refitted the same way.

--control shifts every second linkage's observation times by 365.25 days before pairing
and fitting (Earth sits in the same place but the object has moved), so no real pair can fit:
the joint fits that pass anyway are the false-link rate of the method.

Writes data/asteroids/multi[_ctl].parquet (one row per accepted group, with its fit) and
multi_obs[_ctl].parquet (its observations).
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from fit_links import itf_lines
from fo_run import fit, relabel

ROOT = Path(__file__).resolve().parents[2]
K = np.degrees(0.01720209895)  # deg/day at 1 au
MAX_RMS = 0.35


def shift_year(line: str, days: float) -> str:
    """Move an 80-column MPC line's date by `days` (used by the control)."""
    y, m, d = int(line[15:19]), int(line[20:22]), float(line[23:32])
    t = pd.Timestamp(year=y, month=m, day=int(d)) + pd.Timedelta(days=d - int(d) + days)
    frac = (t - t.normalize()) / pd.Timedelta(days=1)
    return line[:15] + f"{t.year:04d} {t.month:02d} {t.day + frac:09.6f}"[:17] + line[32:]


def accepted(res: pd.DataFrame, nobs: dict[str, int]) -> pd.DataFrame:
    ok = (res.rms < MAX_RMS) & (res.n_used == res.n_obs)
    ok &= res.name.map(nobs) == res.n_obs
    return res[ok]


def merge(pairs: list[tuple[str, ...]]) -> list[tuple[str, ...]]:
    """Groups of linkages joined by any chain of pairs (union-find)."""
    parent: dict[str, str] = {}

    def root(x: str) -> str:
        while parent.setdefault(x, x) != x:
            x = parent[x]
        return x

    for a, b in pairs:
        parent[root(a)] = root(b)
    groups: dict[str, set[str]] = {}
    for x in parent:
        groups.setdefault(root(x), set()).add(x)
    return [tuple(sorted(g)) for g in groups.values()]


def cached_fit(ckpt: Path, objs: dict, workers: int, kw: dict) -> pd.DataFrame:
    """fit(), saved to ckpt so a restarted job (amp orb services rerun) reuses the slow pass."""
    if ckpt.exists():
        return pd.read_parquet(ckpt)
    res = fit(objs, workers, **kw)
    res.to_parquet(ckpt.with_suffix(".partial"))
    ckpt.with_suffix(".partial").rename(ckpt)
    return res


def main(workers: int, control: bool) -> None:
    kw = {"batch": 1, "tag": "c" if control else "x", "timeout": 45}
    links = pd.read_parquet(ROOT / "data/asteroids/links_fit.parquet").dropna(subset=["q"])
    obs = pd.read_parquet(ROOT / "data/asteroids/link_obs.parquet")
    links = links[(links.e < 0.6) & (links.a > 1.0) & (links.a < 6.0)].reset_index(drop=True)
    links["t"] = links.link.map(obs.groupby("link").mjd.mean())
    lines = itf_lines(set(obs.trksub[obs.link.isin(links.link)]))
    shift = set(links.link[1::2]) if control else set()
    per_link = {}
    for link, g in obs[obs.link.isin(links.link)].drop_duplicates("trksub").groupby("link"):
        raw = [x for t in g.trksub for x in lines.get(t, [])]
        per_link[link] = [shift_year(x, 365.25) for x in raw] if link in shift else raw
    if control:
        links.loc[links.link.isin(shift), "t"] += 365.25

    n = K / links.a.to_numpy() ** 1.5
    lam = (links.node + links.peri).to_numpy() + n * (links.t - links.tp).to_numpy()
    cand = []
    for i in range(len(links)):
        j = np.arange(i + 1, len(links))
        dt = links.t.to_numpy()[j] - links.t.to_numpy()[i]
        da = np.abs(links.a.to_numpy()[j] - links.a[i])
        di = np.abs(links.i.to_numpy()[j] - links.i[i])
        dnode = np.abs((links.node.to_numpy()[j] - links.node[i] + 180) % 360 - 180)
        low_i = np.minimum(links.i.to_numpy()[j], links.i[i]) < 2
        nbar = (n[i] + n[j]) / 2
        dlam = np.abs((lam[j] - lam[i] - nbar * dt + 180) % 360 - 180)
        ok = (np.abs(dt) > 150) & (da < 0.2) & (di < 1.5) & ((dnode < 6) | low_i)
        ok &= dlam < 10 + 1.5 * 0.08 * nbar * np.abs(dt)
        cand += [(links.link[i], links.link[k]) for k in j[ok]]
    print(len(cand), "candidate pairs", flush=True)

    def objects(groups: list[tuple[str, ...]], prefix: str) -> tuple[dict, dict, dict]:
        objs, nobs, members = {}, {}, {}
        for k, grp in enumerate(groups):
            name = f"{prefix}{k:05d}"
            objs[name] = [x for lk in grp for x in relabel(per_link[lk], name)]
            nobs[name], members[name] = len(objs[name]), grp
        return objs, nobs, members

    objs, nobs, members = objects(cand, "X")
    ckpt = ROOT / f"data/asteroids/xpairs{'_ctl' if control else ''}.parquet"
    good = accepted(cached_fit(ckpt, objs, workers, kw), nobs)
    pairs = [members[nm] for nm in good.name]
    print(len(pairs), "pairs fit jointly", flush=True)
    if not pairs:
        return

    merged = merge(pairs)
    objs, nobs, members = objects(merged, "M")
    res = fit(objs, workers, **kw)
    keep = accepted(res, nobs).copy()
    # A merged group that fails keeps its best accepted pair.
    failed = [members[nm] for nm in objs if nm not in set(keep.name)]
    fallback = [p for p in pairs if any(set(p) <= set(g) for g in failed)]
    keep["links"] = keep.name.map(lambda nm: "+".join(members[nm]))
    if fallback:
        objs2, nobs2, members2 = objects(fallback, "P")
        res2 = accepted(fit(objs2, workers, **kw), nobs2).copy()
        res2["links"] = res2.name.map(lambda nm: "+".join(members2[nm]))
        res2 = res2.sort_values("rms").drop_duplicates("links")
        keep = pd.concat([keep, res2])
    tag = "_ctl" if control else ""
    keep["n_links"] = keep.links.str.count(r"\+") + 1
    m = keep[["name", "links"]].assign(link=keep.links.str.split("+")).explode("link")
    mo = obs.merge(m[["name", "link"]], on="link")
    keep["span_days"] = keep.name.map(mo.groupby("name").mjd.max() - mo.groupby("name").mjd.min())
    keep.to_parquet(ROOT / f"data/asteroids/multi{tag}.parquet")
    mo.to_parquet(ROOT / f"data/asteroids/multi_obs{tag}.parquet")
    print(len(keep), "multi-opposition objects")
    print(keep.sort_values("span_days", ascending=False).to_string())


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    main(int(args[0]) if args else 1, "--control" in sys.argv)
