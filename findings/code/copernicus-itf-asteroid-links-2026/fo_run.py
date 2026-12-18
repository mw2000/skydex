"""Run find_orb's `fo` on many objects in parallel and return its summary rows.

`fo` writes its one-line-per-object summary to $HOME/.find_orb/sof.txt whatever -O says, so
each worker gets its own HOME (data/asteroids/fo/<tag><k>) holding a copy of ~/.find_orb.
Concurrent callers must pass different tags. fo can spin for many minutes on a hopeless
joint fit, so `timeout` (seconds per object) bounds each call; a timed-out object is unfitted.
`fit(objects, workers)` takes {name: [80-column lines]} and returns one row per fitted
object: name, tp (perihelion MJD), q, e, i, node, peri, a, rms (arcsec), n_used, n_obs, H.
"""

import contextlib
import hashlib
import os
import resource
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
FO = Path.home() / "bin/fo"
CONFIG = Path.home() / ".find_orb"


def read_sof(path: Path) -> pd.DataFrame:
    rows = []
    if path.exists():
        for line in path.read_text().splitlines()[1:]:
            p = line.split()
            if len(p) < 16:
                continue
            tp = p[2]
            tp_mjd = (
                pd.Timestamp(f"{tp[:4]}-{tp[4:6]}-{tp[6:8]}") - pd.Timestamp("1858-11-17")
            ).days
            rows.append(
                {
                    "name": p[0],
                    "tp": tp_mjd + float("0" + tp[8:]),
                    "n_used": int(p[9]),
                    "q": float(p[3]),
                    "i": float(p[4]),
                    "node": float(p[5]),
                    "peri": float(p[6]),
                    "e": float(p[7]),
                    "rms": float(p[8]),
                    "n_obs": int(p[10]),
                    "H": float(p[14]),
                }
            )
    df = pd.DataFrame(
        rows, columns=["name", "tp", "n_used", "q", "i", "node", "peri", "e", "rms", "n_obs", "H"]
    )
    df["a"] = df.q / (1 - df.e)
    return df


def _limit_memory() -> None:
    # A hopeless joint fit can grow fo past the orb's 8 GB cgroup, and the kernel then kills
    # the Python parent instead. Capped, fo fails alone and the object is left unfitted.
    resource.setrlimit(resource.RLIMIT_AS, (1_500_000_000, 1_500_000_000))


def _worker(
    k: int, objects: dict[str, list[str]], batch: int, tag: str, timeout: float
) -> pd.DataFrame:
    home = ROOT / f"data/asteroids/fo/{tag}{k}"
    cfg = home / ".find_orb"
    if not cfg.exists():
        home.mkdir(parents=True, exist_ok=True)
        shutil.copytree(CONFIG.resolve(), cfg, symlinks=True)
    # Results so far, keyed by each object's input lines, so a killed or rerun job resumes.
    done_path = home / "done.parquet"
    done = read_sof(cfg / "missing")
    for other in sorted(home.parent.glob(f"{tag}[0-9]*/done.parquet")):  # any worker's results
        with contextlib.suppress(Exception):  # a sibling may be mid-write
            done = pd.concat([done, pd.read_parquet(other)])
    done = done.drop_duplicates()
    if "key" not in done:
        done["key"] = pd.Series(dtype=str)
    keys = {
        n: hashlib.md5("".join([ln[12:] for ln in objects[n]]).encode()).hexdigest()
        for n in objects
    }
    cached = done.drop_duplicates("key").set_index("key")
    hits = [n for n in objects if keys[n] in cached.index]
    out = [cached.loc[[keys[n] for n in hits]].assign(name=hits).reset_index()]
    names = [n for n in objects if keys[n] not in cached.index]
    for j in range(0, len(names), batch):
        with open(home / "in.txt", "w") as f:
            for n in names[j : j + batch]:
                f.writelines(objects[n])
        (cfg / "sof.txt").unlink(missing_ok=True)
        with contextlib.suppress(subprocess.TimeoutExpired):
            subprocess.run(
                [str(FO), "in.txt", "-O", "."],
                cwd=home,
                env={**os.environ, "HOME": str(home)},
                check=False,
                capture_output=True,
                timeout=timeout * batch,
                preexec_fn=_limit_memory,
            )
        part = read_sof(cfg / "sof.txt")
        part["key"] = part.name.map(keys)
        out.append(part)
        done = pd.concat([done, part])
        done.to_parquet(done_path)
    return pd.concat(out).drop(columns="key")


def fit(
    objects: dict[str, list[str]],
    workers: int = 1,
    batch: int = 10,
    tag: str = "w",
    timeout: float = 60,
) -> pd.DataFrame:
    names = list(objects)
    workers = max(1, min(workers, len(names)))
    if not names:
        return read_sof(ROOT / "data/asteroids/fo/missing")
    # Shuffle (deterministically) so slow objects spread over workers instead of all landing
    # on one when callers interleave fast and slow kinds.
    names = sorted(names, key=lambda n: hashlib.md5(n.encode()).hexdigest())
    parts = [{n: objects[n] for n in names[k::workers]} for k in range(workers)]
    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(lambda k: _worker(k, parts[k], batch, tag, timeout), range(workers)))
    return pd.concat(res).drop_duplicates("name", keep="last").reset_index(drop=True)


def relabel(lines: list[str], name: str) -> list[str]:
    """80-column lines with columns 1-12 replaced by `name` as a temporary designation.
    Use a plain name (not a packed designation such as K10T29M), or fo prints it unpacked
    as two words and the summary parse breaks."""
    return [f"     {name:<7}" + ln[12:] for ln in lines]
