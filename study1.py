"""Study 1 only. No grouping by starting score or reversal."""
from decimal import Decimal as D
import numpy as np
from cohort import (
    Panels,
    complete,
    score,
    cohorts,
    fast,
    match,
    both,
    subset,
    NAMES,
    require,
)
from estimates import cells, indices, grouped, rate, proportion, quantile, summary


def baseline(rows):
    def continuous(x):
        return dict(
            available=len(x),
            missing=len(rows) - len(x),
            mean=float(np.mean(x)) if x else None,
            sd=float(np.std(x, ddof=1)) if len(x) > 1 else None,
        )

    def categories(key, num):
        vals = [r[key] for r in rows if r[key] is not None]
        return dict(
            available=len(vals),
            missing=len(rows) - len(vals),
            categories={
                i: proportion(vals.count(i), len(vals)) for i in range(1, num + 1)
            },
        )

    return dict(
        age=continuous([r["MXPAXTMR"] / 12 for r in rows]),
        first_score=continuous([score(r, 0)[1] for r in rows if complete(r, 0)]),
        HSSEX=categories("HSSEX", 2),
        DMARETHN=categories("DMARETHN", 4),
    )


def distribution(d, idx):
    n = len(d)

    def stats(x):
        return np.column_stack(
            (
                x.mean(axis=1),
                x.std(axis=1, ddof=1) if n >= 2 else np.full(len(x), np.nan),
                np.quantile(x, [0.5, 0.025, 0.975], axis=1, method="linear").T,
                np.quantile(abs(x), 0.95, axis=1, method="linear"),
            )
        )

    points = stats(d[None, :])[0] if n else np.full(6, np.nan)
    draws = (
        np.vstack([stats(d[idx[i : i + 250]]) for i in range(0, len(idx), 250)])
        if n
        else np.empty((0, 6))
    )
    return {
        key: summary(points[j], draws[:, j], n)
        for j, key in enumerate(
            ["mean", "sample_sd", "median", "p2.5", "p97.5", "p95_abs"]
        )
    }


def contributions(panel, mask, idx):
    table = {}
    for j, key in enumerate(NAMES):
        x = panel.contrib[:, j]
        table[key] = dict(
            signed=summary(*grouped(x, mask, idx)),
            absolute=summary(*grouped(abs(x), mask, idx)),
        )
    if mask.any():
        require(
            abs(
                sum(v["signed"]["value"] for v in table.values())
                - panel.delta[mask].mean()
            )
            < 1e-9,
            "Mean contributions do not sum",
        )
    return table


def drop_rate(rows, **kwargs):
    return rate(Panels(rows, **kwargs).compare(-5) <= 0)


def histogram(delta):
    # Each bin includes its left edge. Mark exact decision thresholds separately.
    low = min(-10, int(np.floor(delta.min()))) if len(delta) else -10
    high = max(10, int(np.floor(delta.max())) + 1) if len(delta) else 10
    y, x = np.histogram(delta, bins=np.arange(low, high + 1))
    return {"edges": x.tolist(), "counts": y.tolist()}


def draw_histogram(hist):
    x, y = hist["edges"], hist["counts"]
    w = 840 / (x[-1] - x[0])
    peak = max(1, max(y))
    X = lambda v: 70 + (v - x[0]) * w
    s = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 475" width="960" height="475" font-family="Helvetica,Arial,sans-serif" fill="#102947">',
        '<rect width="960" height="475" fill="white"/>',
        '<text x="70" y="38" font-size="23" font-weight="bold">Change in clinical PhenoAge on retest</text>',
        f'<text x="70" y="64" font-size="15">Adults per one-year interval   ·   n = {sum(y):,}   ·   NHANES III</text>',
    ]
    for t in sorted({round(peak * z / 4) for z in range(5)}):
        level = 385 - 275 * t / peak
        s.append(
            f'<path d="M70 {level}h840" stroke="#d5dee8"/><text x="56" y="{level+5}" text-anchor="end">{t}</text>'
        )
    for v, c in zip(x, y):
        height = 275 * c / peak
        s.append(
            f'<rect x="{X(v)}" y="{385-height}" width="{w*.95}" height="{height}" fill="#397aa4"/>'
        )
    for v in (-5, 0, 5):
        color = "#be4b21" if v else "#17324b"
        s.append(
            f'<path d="M{X(v)} 103V385" stroke="{color}" stroke-dasharray="6 3" stroke-width="2"/><text x="{X(v)}" y="95" text-anchor="middle" fill="{color}">{v:+d}</text>'
        )
    tick = max(5, 5 * int(np.ceil((x[-1] - x[0]) / 75)))
    for v in range(tick * int(np.ceil(x[0] / tick)), x[-1] + 1, tick):
        s.append(f'<text x="{X(v)}" y="410" text-anchor="middle">{v}</text>')
    s.append(
        '<text x="490" y="451" font-size="17" text-anchor="middle">Visit 2 minus visit 1 (years)</text></svg>'
    )
    return "\n".join(s)


def analyze(adults, full, main, flow):
    panel = Panels(main)
    main = panel.rows
    n = len(main)
    idx = indices(n)
    decline = panel.compare(-5) <= 0
    signs = panel.compare(0)
    crp = [np.array([r[key] == D(".21") for r in main], bool) for key in ("CRP", "CRR")]
    selected = {r["SEQN"] for r in main}
    checks = cohorts(full, main)
    restricted = {}
    for label, fn in [("fasted", fast), ("session", match), ("both", both)]:
        known = sum(fn(r) is not None for r in main)
        keep = subset(main, fn)
        restricted[label] = dict(
            missing=n - known, failed=known - len(keep), **drop_rate(keep)
        )
    transitions = {"missing": restricted["fasted"]["missing"]}
    for a, b in [(False, False), (False, True), (True, False), (True, True)]:
        part = [
            r
            for r in main
            if fast(r) is not None and (r["PHPFAST"] >= 8, r["PHRFAST"] >= 8) == (a, b)
        ]
        g = Panels(part)
        m = len(part)
        label = ("8+" if a else "<8") + " to " + ("8+" if b else "<8")
        transitions[label] = dict(
            drop=rate(g.compare(-5) <= 0),
            glucose=summary(*grouped(g.contrib[:, 2], np.ones(m, bool), indices(m))),
        )
    require(
        sum(t["drop"]["n"] for k, t in transitions.items() if k != "missing")
        + transitions["missing"]
        == n,
        "Fasting count failed",
    )
    return dict(
        flow=flow,
        primary=rate(decline),
        changes=dict(
            increase=rate(signs > 0),
            unchanged=rate(signs == 0),
            smaller_decrease=rate((signs < 0) & ~decline),
        ),
        distribution=distribution(panel.delta, idx),
        histogram=histogram(panel.delta),
        thresholds={
            k: dict(down=rate(panel.compare(-k) <= 0), up=rate(panel.compare(k) >= 0))
            for k in (1, 3, 5, 10)
        },
        markers=dict(
            all_pairs=contributions(panel, np.ones(n, bool), idx),
            declines=contributions(panel, decline, idx),
        ),
        crp_coding={k: rate(v) for k, v in cells(*crp).items()},
        selection=dict(
            included=baseline(main),
            other_age_eligible=baseline(
                [r for r in adults if r["SEQN"] not in selected]
            ),
        ),
        restricted=restricted,
        transitions=transitions,
        sensitivity=dict(
            crp_le_1=drop_rate(checks["02"]),
            all_intervals=drop_rate(full),
            unknown_days=drop_rate(checks["03c"]),
            advanced_age=drop_rate(main, advance=True),
            crp_015=drop_rate(main, swap=True),
        ),
    )
