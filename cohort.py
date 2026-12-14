"""Shared NHANES III decoding and cohort. No data access at import."""
from collections import Counter
from pathlib import Path
from decimal import Decimal as D, localcontext
import re, hashlib, json, math
import numpy as np

# 1-based inclusive bytes, missing token, low, high. CRP gap handled separately.
LAB = {
    "SEQN": (1, 5, None, 3, 53623),
    "MXPAXTMR": (1236, 1239, None, 12, 1080),
    "HSSEX": (15, 15, None, 1, 2),
    "DMARETHN": (12, 12, None, 1, 4),
    "MXPSESSR": (1234, 1234, None, 1, 3),
    "PHPFAST": (1263, 1267, "88888", 0, 39.13),
    "AMPSI": (1849, 1851, "888", 9, 61),
    "CEPSI": (1788, 1793, "888888", 26.5, 1228.8),
    "SGPSI": (1761, 1765, "88888", 2.05, 31.7),
    "CRP": (1667, 1671, "88888", 0.21, 25.2),
    "LMPPCNT": (1283, 1287, "88888", 3.2, 83.2),
    "MVPSI": (1340, 1344, "88888", 51.2, 122.8),
    "RWP": (1360, 1364, "88888", 7.8, 31.95),
    "APPSI": (1835, 1838, "8888", 17, 952),
    "WCPSI": (1278, 1282, "88888", 1.75, 71.35),
}
LABSE = {
    "SEQN": (1, 5, None, 9, 53616),
    "MXPRDAYS": (9, 10, None, 0, 52),
    "MXRSESSR": (6, 6, None, 1, 3),
    "PHRFAST": (28, 32, "88888", 0.03, 40.73),
    "AMRSI": (580, 581, None, 25, 53),
    "CERSI": (526, 530, None, 44.2, 990.1),
    "SGRSI": (502, 506, None, 2.11, 28.25),
    "CRR": (419, 422, "8888", 0.21, 10.3),
    "LMRPCNT": (48, 52, "88888", 4.85, 82.4),
    "MVRSI": (104, 108, "88888", 57.6, 106.7),
    "RWR": (124, 128, "88888", 11.1, 23.4),
    "APRSI": (569, 571, None, 18, 620),
    "WCRSI": (43, 47, "88888", 2.5, 32.5),
}
KEYS = [list(t)[-9:] for t in (LAB, LABSE)]
NAMES = [
    "Albumin",
    "Creatinine",
    "Serum glucose",
    "CRP",
    "Lymphocytes",
    "Mean cell volume",
    "Red cell distribution width",
    "Alkaline phosphatase",
    "White blood cells",
]
BETA = np.array(
    [-0.0336, 0.0095, 0.1953, 0.0954, -0.012, 0.0268, 0.3306, 0.00188, 0.0554]
)
INTS = set("SEQN MXPAXTMR HSSEX DMARETHN MXPRDAYS MXPSESSR MXRSESSR".split())
URLS = {
    name
    + "."
    + ext: "https://wwwn.cdc.gov/nchs/data/nhanes3/"
    + folder
    + "/"
    + name
    + "."
    + ext
    for name, folder in (("lab", "1a"), ("labse", "3a"))
    for ext in ("sas", "dat")
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify_layout(path, spec):
    s = Path(path).read_text(encoding="latin1")
    for key, (i, j, *_) in spec.items():
        span = str(i) + (r"\s*-\s*" + str(j) if j != i else "")
        require(
            re.search(r"\b" + key + r"\s+" + span + r"(?![\d-])", s, re.I),
            f"SAS layout mismatch for {key}",
        )


def decode(line, key, spec):
    i, j, sentinel, lo, hi = spec[key]
    require(len(line) >= j, "Truncated record at " + key)
    raw = line[i - 1 : j].strip().decode("ascii")
    if not raw or raw == sentinel:
        return None
    require(
        re.fullmatch(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)", raw),
        "Unexpected token in " + key,
    )
    v = D(raw)
    require(D(str(lo)) <= v <= D(str(hi)), "Range check failed for " + key)
    if key in ("CRP", "CRR"):
        require(v == D(".21") or v >= D(".30"), "Invalid CRP gap")
    if key in INTS:
        require(v == int(v), "Expected integer in " + key)
        return int(v)
    return v


def read(path, spec):
    with Path(path).open("rb") as f:
        return [{k: decode(line.rstrip(b"\r\n"), k, spec) for k in spec} for line in f]


def unique(rows):
    counts = Counter(r["SEQN"] for r in rows)
    clean = {
        r["SEQN"]: r for r in rows if r["SEQN"] is not None and counts[r["SEQN"]] == 1
    }
    return clean, dict(
        total=len(rows),
        missing_id=counts[None],
        duplicate_rows=sum(n for k, n in counts.items() if k is not None and n > 1),
        unique_retained=len(clean),
    )


def adult(m):
    return m is not None and 240 <= m < 1080


def in_window(d):
    return d is not None and 7 <= d <= 30


def complete(r, visit):
    return all(r[k] is not None for k in KEYS[visit])


def fast(r):
    a, b = r["PHPFAST"], r["PHRFAST"]
    return None if None in (a, b) else min(a, b) >= 8


def match(r):
    a, b = r["MXPSESSR"], r["MXRSESSR"]
    return None if None in (a, b) else a == b and a in (1, 2, 3)


def both(r):
    return None if None in (fast(r), match(r)) else fast(r) and match(r)


def low_crp(r):
    return max(r["CRP"], r["CRR"]) <= 1


def subset(rows, fn):
    return [r for r in rows if fn(r)]


def assemble(first, second):
    a, fa = unique(first)
    b, fb = unique(second)
    adults = [r for k, r in sorted(a.items()) if adult(r["MXPAXTMR"])]
    linked = [r | b[r["SEQN"]] for r in adults if r["SEQN"] in b]
    linked_days = [r["MXPRDAYS"] for r in linked]
    timed = subset(linked, lambda r: in_window(r["MXPRDAYS"]))
    full = subset(linked, lambda r: complete(r, 0) and complete(r, 1))
    main = subset(full, lambda r: in_window(r["MXPRDAYS"]))
    days = [r["MXPRDAYS"] for r in main]
    ages = [r["MXPAXTMR"] for r in a.values()]
    flow = dict(
        LAB=fa,
        LABSE=fb,
        missing_age=ages.count(None),
        under_20=sum(m is not None and m < 240 for m in ages),
        topcoded=ages.count(1080),
        age_eligible=len(adults),
        no_match=len(adults) - len(linked),
        linked=len(linked),
        unknown_days=linked_days.count(None),
        below_7=sum(d is not None and d < 7 for d in linked_days),
        above_30=sum(d is not None and d > 30 for d in linked_days),
        timed=len(timed),
        missing_before_complete_case={
            k: sum(r[k] is None for r in timed) for keys in KEYS for k in keys
        },
        incomplete=len(timed) - len(main),
        primary=len(main),
        days_min_median_max=[min(days), float(np.median(days)), max(days)]
        if days
        else None,
    )
    return adults, full, main, flow


def cohorts(full, main):
    return {
        "01a": subset(main, fast),
        "01b": subset(main, both),
        "02": subset(main, low_crp),
        "03a": full,
        "03b": subset(full, lambda r: r["MXPRDAYS"] is not None),
        "03c": subset(full, lambda r: r["MXPRDAYS"] is None),
    }


def stable(x):
    return 141.50 + (x + np.log(0.00553 * 1.51714 / 0.0076927)) / 0.09165


def inputs(r, t, swap=False):
    panel = [r[k] for k in KEYS[t]]
    if swap and panel[3] == D(".21"):
        panel[3] = D(".15")
    return panel


def score(r, t, advance=False, swap=False):
    age = r["MXPAXTMR"] / 12 + (r["MXPRDAYS"] / 365.25 if advance and t else 0.0)
    x = np.array(inputs(r, t, swap), dtype=np.float64)
    x[3] = np.log(x[3])
    p = float(stable(-19.907 + 0.0804 * age + BETA @ x))
    require(math.isfinite(p), "Nonfinite score")
    return age, p, x


def exact(r, t, advance, swap):
    age = D(r["MXPAXTMR"]) / 12 + (
        D(r["MXPRDAYS"]) / D("365.25") if advance and t else 0
    )
    vals = inputs(r, t, swap)
    vals[3] = vals[3].ln()
    x = D("-19.907") + D(".0804") * age + sum(D(str(b)) * v for b, v in zip(BETA, vals))
    return age, x


def boundary(v, k, precise):
    # Return sign of v-k. Recompute from original values only near the boundary.
    if abs(v - k) > 1e-9:
        return 1 if v > k else -1
    with localcontext() as ctx:
        ctx.prec = 50
        a, b = precise()
        return int(a > b) - int(a < b)


class Panels:
    def __init__(self, rows, advance=False, swap=False):
        self.rows = sorted(rows, key=lambda r: r["SEQN"])
        self.advance, self.swap = advance, swap
        self.age = np.empty((len(rows), 2))
        self.p = np.empty_like(self.age)
        self.contrib = np.empty((len(rows), 9))
        for i, r in enumerate(self.rows):
            a, b = [score(r, t, advance, swap) for t in range(2)]
            self.age[i] = [a[0], b[0]]
            self.p[i] = [a[1], b[1]]
            self.contrib[i] = (b[2] - a[2]) * BETA / 0.09165
        self.delta = self.p[:, 1] - self.p[:, 0]
        require(
            np.allclose(
                self.contrib.sum(axis=1)
                + np.diff(self.age, axis=1).ravel() * 0.0804 / 0.09165,
                self.delta,
                atol=1e-9,
                rtol=0,
            ),
            "Decomposition failed",
        )

    def exact_change(self, i, k):
        if self.rows[i] is None:  # synthetic scores only
            return D.from_float(self.p[i, 1]) - D.from_float(self.p[i, 0]), D(k)
        x = [exact(self.rows[i], t, self.advance, self.swap)[1] for t in range(2)]
        return x[1] - x[0], D(".09165") * k

    def compare(self, k):
        return np.array(
            [
                boundary(v, k, lambda: self.exact_change(i, k))
                for i, v in enumerate(self.delta)
            ],
            int,
        )

    def exact_high(self, i, t, k):
        if self.rows[i] is None:
            return D.from_float(self.p[i, t]) - D.from_float(self.age[i, t]), D(k)
        a, x = exact(self.rows[i], t, self.advance, self.swap)
        offset = (D(".00553") * D("1.51714") / D(".0076927")).ln()
        return D("141.50") + (x + offset) / D(".09165") - a, D(k)

    def high(self, t, k):
        return np.array(
            [
                boundary(v, k, lambda: self.exact_high(i, t, k)) >= 0
                for i, v in enumerate(self.p[:, t] - self.age[:, t])
            ],
            bool,
        )
