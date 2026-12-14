"""Aggregate estimators. Inputs must be sorted by integer SEQN."""
import math
import numpy as np


def proportion(k, n):
    k, n = int(k), int(n)
    if not n:
        return dict(k=0, n=0, pct=None, wilson95=None)
    z = 1.959963984540054
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return dict(
        k=k,
        n=n,
        pct=100 * p,
        wilson95=[100 * (c - h) if k else 0, 100 * (c + h) if k < n else 100],
    )


def rate(mask):
    return proportion(np.sum(mask), len(mask))


def newcombe(a, b):
    if not a["n"] or not b["n"]:
        return None
    x, y = a["pct"], b["pct"]
    l, u = a["wilson95"]
    m, v = b["wilson95"]
    return [x - y - math.hypot(x - l, v - y), x - y + math.hypot(u - x, y - m)]


def indices(n):
    if not n:
        return np.empty((0, 0), dtype=np.int64)
    rng = np.random.Generator(np.random.PCG64(20261213))
    return rng.integers(0, n, size=(10000, n), dtype=np.int64)


def quantile(x, q):
    return np.quantile(x, q, method="linear")


def summary(observed, draws, *sizes):
    valid = draws[np.isfinite(draws)]
    ci = (
        quantile(valid, [0.025, 0.975]).tolist()
        if min(sizes) >= 2 and len(valid) >= 9500
        else None
    )
    return dict(
        value=float(observed) if np.isfinite(observed) else None,
        n=[int(n) for n in sizes],
        valid=len(valid),
        bootstrap95=ci,
        potentially_unstable=ci is not None and min(sizes) < 30,
    )


def grouped(data, mask, idx, median=False):
    """Reapply membership to every occurrence in each resampled row."""
    out = np.full(len(idx), np.nan)
    n = int(mask.sum())
    if n:
        for offset in range(0, len(idx), 250):
            chunk = idx[offset : offset + 250]
            keep = mask[chunk]
            counts = keep.sum(axis=1)
            nonempty = counts > 0
            values = data[chunk]
            if median:
                m = (
                    np.nanmedian(
                        np.where(keep[nonempty], values[nonempty], np.nan), axis=1
                    )
                    if nonempty.any()
                    else []
                )
            else:
                m = np.where(keep, values, 0.0).sum(axis=1)[nonempty] / counts[nonempty]
            out[offset : offset + len(chunk)][nonempty] = m
    point = (np.median if median else np.mean)(data[mask]) if n else np.nan
    return point, out, n


def contrast(a, b):
    return summary(a[0] - b[0], a[1] - b[1], a[2], b[2])


def cells(a, b):
    return {
        "both": a & b,
        "visit1_only": a & ~b,
        "visit2_only": ~a & b,
        "neither": ~a & ~b,
    }
