"""Run the multi-sector BLS on cached light curves and write one row per (star, signal).

For each star: clean, detrend, clip flares, bin to 10 minutes, weight each bin by its
sector's robust scatter, search P = 0.5-P_MAX d, then mask the best signal and search
again (up to N_SIGNALS). Each signal gets the statistics later vetting needs:
SNR, SDE, number of transits with data, the share of delta-chi2 from the strongest
single transit, odd/even depths, and the depth at phase 0.5.

Usage: python search_lc.py <data/tess-transits> <tics.txt> <out.parquet> <workers> [--invert]
"""

import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import bls
import numpy as np
import pandas as pd

P_MIN_D = 0.5
P_MAX_D = 15.0
QFRACS_D = np.array([0.02, 0.03, 0.045, 0.07, 0.1])  # durations at P = 1 d, scale P^(1/3)
N_SIGNALS = 1
GRID_DRIFT = 0.75  # a transit may drift this many shortest durations across the baseline
MIN_POINTS = 2000


def prepare(
    path: Path, invert: bool = False
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None:
    """Binned (time, flux-1, weight, sector) for the search, or None if too little data.

    invert=True is the null control: the flattened flux is mirrored about 1, so real dips
    become bumps the search cannot find and any "transit" it reports comes from noise or
    systematics. Outliers are clipped on both sides there, so flares do not become dips.
    """
    lc = dict(np.load(path))
    t, f, _, s = bls.clean(lc)
    if len(t) < MIN_POINTS:
        return None
    flat, keep = bls.detrend(t, f)
    if invert:
        resid = flat - 1.0
        mad = 1.4826 * np.median(np.abs(resid - np.median(resid)))
        keep &= resid > -bls.FLARE_SIGMA * mad
        flat = 2.0 - flat
    t, flat, s = t[keep], flat[keep], s[keep]
    tb, fb, nb = bls.bin_lc(t, flat, bls.BIN_D)
    sb = np.interp(tb, t, s).round().astype(np.int16)
    w = np.zeros_like(fb)
    for sec in np.unique(sb):
        m = sb == sec
        r = fb[m] - np.median(fb[m])
        sig = 1.4826 * np.median(np.abs(r))
        w[m] = 1.0 / sig**2 if sig > 0 else 0.0
    return tb, fb - 1.0, w, sb


def transit_stats(
    t: np.ndarray, f: np.ndarray, w: np.ndarray, p: float, t0: float, dur: float
) -> dict[str, float]:
    """Per-transit evidence for one box signal (f is flux - 1)."""
    ph = ((t - t0) / p + 0.5) % 1.0 - 0.5  # 0 at mid-transit
    epoch = np.round((t - t0) / p).astype(np.int64)
    intr = np.abs(ph * p) < dur / 2
    out: dict[str, float] = {}
    dchi = []
    depths = {0: [], 1: []}
    for e in np.unique(epoch[intr]):
        m = intr & (epoch == e)
        sw = w[m].sum()
        if sw <= 0:
            continue
        d = -(w[m] * f[m]).sum() / sw
        dchi.append(d * abs(d) * sw)
        depths[int(e % 2)].append((d, sw))
    dchi_arr = np.array(dchi)
    pos = dchi_arr[dchi_arr > 0]
    out["n_tr"] = float(len(dchi_arr))
    out["max_single_frac"] = float(pos.max() / pos.sum()) if pos.size else 1.0
    out["n_tr_pos"] = float((dchi_arr > 0).sum())
    for k, name in ((0, "even"), (1, "odd")):
        if depths[k]:
            d, sw = np.array(depths[k]).T
            out[f"depth_{name}"] = float((d * sw).sum() / sw.sum())
            out[f"depth_{name}_err"] = float(1 / np.sqrt(sw.sum()))
        else:
            out[f"depth_{name}"] = out[f"depth_{name}_err"] = np.nan
    sec = np.abs((np.abs(ph) - 0.5) * p) < dur / 2
    sws = w[sec].sum()
    out["depth_sec"] = float(-(w[sec] * f[sec]).sum() / sws) if sws > 0 else np.nan
    out["depth_sec_err"] = float(1 / np.sqrt(sws)) if sws > 0 else np.nan
    return out


def search_star(args: tuple[Path, int, bool]) -> list[dict[str, float]]:
    root, tic, invert = args
    path = root / "lc" / f"{tic}.npz"
    try:
        prep = prepare(path, invert)
    except Exception as e:  # a corrupt cache file is reported, not fatal
        return [{"tic": tic, "error": f"{type(e).__name__}: {e}"}]
    if prep is None:
        return []
    t, f, w, s = prep
    span = t[-1] - t[0]
    freqs = bls.frequency_grid(span, P_MIN_D, min(P_MAX_D, span / 2), QFRACS_D[0], GRID_DRIFT)
    rows = []
    mask = np.ones(len(t), bool)
    for k in range(N_SIGNALS):
        tt, ff, ww = t[mask], f[mask], w[mask]
        power, depth, t0, dur = bls.bls_search(tt, ff, ww, freqs, QFRACS_D)
        # SDE against a running median of the spectrum, so red-noise rise at long P is removed
        lp = pd.Series(power).rolling(501, center=True, min_periods=1).median().to_numpy()
        rel = power - lp
        i = int(np.argmax(rel))
        sde = rel[i] / (1.4826 * np.median(np.abs(rel - np.median(rel))) + 1e-12)
        p = 1 / freqs[i]
        row = {
            "tic": tic,
            "sig": k,
            "period_d": p,
            "t0_btjd": t0[i],
            "dur_d": dur[i],
            "depth": depth[i],
            "snr": float(np.sqrt(power[i])),
            "sde": float(sde),
            "n_sectors": float(len(np.unique(s))),
            "span_d": float(span),
            "n_bins": float(len(tt)),
        }
        row.update(transit_stats(tt, ff, ww, p, t0[i], dur[i]))
        rows.append(row)
        ph = ((t - t0[i]) / p + 0.5) % 1.0 - 0.5
        mask &= np.abs(ph * p) > dur[i]
    return rows


def main(root: Path, tic_file: Path, out: Path, workers: int, invert: bool) -> None:
    """Search every cached star in tic_file; resumable, and safe under a restarting service.

    `amp orb service` reruns a command that exits, even with status 0, so the finished file
    is only ever written by a rename and a rerun that finds it exits at once. Progress goes
    to <out>.partial.parquet, and a restarted run skips the stars already in it.
    """
    if out.exists():
        print("already done", out, flush=True)
        return
    partial = out.with_suffix(".partial.parquet")
    rows: list[dict[str, float]] = []
    if partial.exists():
        rows = pd.read_parquet(partial).to_dict("records")
    seen = {int(r["tic"]) for r in rows}
    tics = [int(x) for x in tic_file.read_text().split()]
    tics = [t for t in tics if t not in seen and (root / "lc" / f"{t}.npz").exists()]
    with ProcessPoolExecutor(workers) as pool:
        jobs = [(root, t, invert) for t in tics]
        for i, r in enumerate(pool.map(search_star, jobs, chunksize=1)):
            rows.extend(r)
            if i % 200 == 0:
                print(i, len(tics), flush=True)
                pd.DataFrame(rows).to_parquet(partial)
    pd.DataFrame(rows).to_parquet(partial)
    partial.rename(out)
    print("done", len(seen) + len(tics), len(rows), flush=True)


if __name__ == "__main__":
    invert = "--invert" in sys.argv
    args = [a for a in sys.argv[1:] if a != "--invert"]
    main(Path(args[0]), Path(args[1]), Path(args[2]), int(args[3]), invert)
