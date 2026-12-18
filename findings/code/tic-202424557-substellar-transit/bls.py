"""Detrending and a box-least-squares search over stacked multi-sector TESS light curves.

Light curves span up to ~2000 days, so the frequency grid must be fine: a trial period
is kept only if a transit at the first epoch drifts less than half a duration by the last.
The search is a numba loop over (frequency, duration) with O(N) phase-binning per
frequency, so one star with ~100k binned points and ~300k frequencies takes tens of seconds.
"""

import numba
import numpy as np

BIN_D = 20.0 / 1440.0  # light curves are averaged into 20-minute bins before the search
DETREND_WINDOW_D = 0.75  # running median; >= 3x the longest M-dwarf transit searched
FLARE_SIGMA = 3.0  # points this far above the trend are clipped (flares, cosmic rays)
SEGMENT_GAP_D = 0.5  # gaps longer than this start a new detrending segment


def clean(lc: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """(time_btjd, rel_flux, rel_err, sector) of good cadences, each sector normalised to 1."""
    t, f, e, q, s = lc["time"], lc["flux"], lc["flux_err"], lc["quality"], lc["sector"]
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (q == 0) & (f > 0)
    t, f, e, s = t[ok], f[ok].astype(np.float64), e[ok].astype(np.float64), s[ok]
    order = np.argsort(t)
    t, f, e, s = t[order], f[order], e[order], s[order]
    for sec in np.unique(s):
        m = s == sec
        med = np.median(f[m])
        f[m] /= med
        e[m] /= med
    return t, f, e, s


@numba.njit(cache=True)
def running_median(t: np.ndarray, f: np.ndarray, window_d: float, gap_d: float) -> np.ndarray:
    """Median of f within +-window_d/2 of each point, not crossing gaps > gap_d."""
    n = len(t)
    out = np.empty(n)
    seg_start = 0
    lo = 0
    hi = 0
    for i in range(n):
        if i > 0 and t[i] - t[i - 1] > gap_d:
            seg_start = i
            lo = i
        while lo < i and t[lo] < t[i] - window_d / 2:
            lo += 1
        lo = max(lo, seg_start)
        hi = max(hi, i)
        while hi + 1 < n and t[hi + 1] <= t[i] + window_d / 2 and t[hi + 1] - t[hi] <= gap_d:
            hi += 1
        out[i] = np.median(f[lo : hi + 1])
    return out


def detrend(t: np.ndarray, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(flattened flux, keep mask): divide by a running median, clip upward outliers."""
    trend = running_median(t, f, DETREND_WINDOW_D, SEGMENT_GAP_D)
    flat = f / trend
    resid = flat - 1.0
    mad = 1.4826 * np.median(np.abs(resid - np.median(resid)))
    keep = resid < FLARE_SIGMA * mad
    return flat, keep


def bin_lc(t: np.ndarray, f: np.ndarray, bin_d: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(time, mean flux, count) in fixed bins of bin_d; empty bins dropped."""
    idx = np.floor((t - t[0]) / bin_d).astype(np.int64)
    uniq, inv, cnt = np.unique(idx, return_inverse=True, return_counts=True)
    fs = np.bincount(inv, weights=f)
    ts = np.bincount(inv, weights=t)
    return ts / cnt, fs / cnt, cnt.astype(np.float64)


def frequency_grid(
    span_d: float, p_min_d: float, p_max_d: float, dur_min_d: float, drift: float
) -> np.ndarray:
    """Frequencies (1/d) with steps small enough that a transit of duration >= dur_min_d
    (scaled as P^(1/3) from a 1-day period) drifts < drift durations over span_d."""
    freqs = []
    f = 1.0 / p_max_d
    while f < 1.0 / p_min_d:
        p = 1.0 / f
        dur = dur_min_d * p ** (1.0 / 3.0)
        freqs.append(f)
        f += drift * dur / (p * span_d)
    return np.array(freqs)


@numba.njit(cache=True, fastmath=True)
def bls_search(
    t: np.ndarray, f: np.ndarray, w: np.ndarray, freqs: np.ndarray, qfracs: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """For each frequency, the best box (max delta-chi2 for a dip) over durations qfracs*P_1d.

    t, f, w: binned time, flux - 1, inverse-variance weights (length N).
    qfracs: durations in days at P = 1 d, ascending; scaled by P^(1/3) at each trial period.
    Phase bins are a third of the shortest duration.
    Returns (power = delta chi2, depth, t0, duration_d), each len(freqs).
    """
    nf = len(freqs)
    power = np.zeros(nf)
    depth = np.zeros(nf)
    t0 = np.zeros(nf)
    dur = np.zeros(nf)
    maxbins = int(3.0 / (qfracs[0] * freqs.min() ** (2.0 / 3.0))) + 2
    sw = np.zeros(maxbins)
    swf = np.zeros(maxbins)
    tref = t[0]
    dt = t - tref
    wf = w * f
    for k in range(nf):
        p = 1.0 / freqs[k]
        fk = freqs[k]
        nbins = int(3.0 * p / (qfracs[0] * p ** (1.0 / 3.0)))
        sw[:nbins] = 0.0
        swf[:nbins] = 0.0
        for i in range(len(dt)):
            x = dt[i] * fk
            b = int((x - np.floor(x)) * nbins)
            if b >= nbins:
                b = nbins - 1
            sw[b] += w[i]
            swf[b] += wf[i]
        best = 0.0
        for qi in range(len(qfracs)):
            dd = qfracs[qi] * p ** (1.0 / 3.0)
            nw = int(round(dd / p * nbins))
            nw = max(nw, 1)
            if nw > nbins // 4:
                continue
            a = 0.0
            c = 0.0
            for j in range(nw):
                a += sw[j]
                c += swf[j]
            for j in range(nbins):
                if a > 0 and c < 0:
                    dchi = c * c / a
                    if dchi > best:
                        best = dchi
                        power[k] = dchi
                        depth[k] = -c / a
                        t0[k] = tref + p * ((j + nw / 2.0) / nbins)
                        dur[k] = nw * p / nbins
                jo = j
                jn = (j + nw) % nbins
                a += sw[jn] - sw[jo]
                c += swf[jn] - swf[jo]
    return power, depth, t0, dur
