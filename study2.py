"""Study 2 only. Use run.py after public Study 1 report and dated disclosure."""
import numpy as np
from cohort import Panels, cohorts, require
from estimates import indices, grouped, cells, contrast, summary, rate, newcombe


def sign_rule(a, b):
    if a["value"] is None or b["value"] is None:
        return "unassessable"
    if min(a["value"], b["value"]) <= 0:
        return "fails"
    for item in (a, b):
        ci = item["bootstrap95"]
        if ci is None or ci[0] <= 0 <= ci[1]:
            return "directionally consistent, magnitude uncertain"
    return "both point estimates positive"


def estimate(panel, k=5, prior=None):
    n = len(panel.delta)
    h1, h2 = [panel.high(t, k) for t in (0, 1)]
    d = -panel.delta
    if prior is not None:
        events = panel.compare(-5) <= 0
        require(
            h1.sum() + (~h1).sum() == prior["n"]
            and int(events[h1].sum() + events[~h1].sum()) == prior["k"],
            "Study 1 reconciliation failed",
        )
    if not panel.advance:
        require(
            abs(d[h1].sum() - d[h2].sum() - abs(d[h1 ^ h2]).sum()) < 1e-9,
            "Fixed-age identity failed",
        )
    idx = indices(n)
    forward, reverse = grouped(d, h1, idx), grouped(-d, h2, idx)
    result = dict(
        n=n,
        forward=summary(*forward),
        reverse=summary(*reverse),
        forward_minus_reverse=contrast(forward, reverse),
    )
    if prior is None:
        return result
    result["prediction"] = sign_rule(result["forward"], result["reverse"])
    result["reconciled_with_study1"] = True
    result["cells_P1_minus_P2"] = {
        label: summary(*grouped(d, mask, idx)) for label, mask in cells(h1, h2).items()
    }
    for name, mask, drop, any_drop, five in [
        ("forward", h1, d, panel.compare(0) < 0, events),
        ("reverse", h2, -d, panel.compare(0) > 0, panel.compare(5) >= 0),
    ]:
        out = {}
        for key, m in [("high", mask), ("complement", ~mask)]:
            out[key] = dict(
                median=summary(*grouped(drop, m, idx, median=True)),
                any_drop=rate(any_drop[m]),
                five_year=rate(five[m]),
            )
        out["high_mean_excess_by_visit"] = [
            summary(*grouped(panel.p[:, t] - panel.age[:, t], mask, idx))
            for t in (0, 1)
        ]
        diff = contrast(
            grouped(five * 100.0, mask, idx), grouped(five * 100.0, ~mask, idx)
        )
        diff["newcombe95"] = newcombe(
            out["high"]["five_year"], out["complement"]["five_year"]
        )
        out["rate_difference_pp"] = diff
        result[name + "_secondary"] = out
    return result


def analyze(full, main, flow, prior):
    require(flow == prior["flow"], "Study 1 cohort flow mismatch")
    panel = Panels(main)
    primary = estimate(panel, prior=prior["primary"])
    other = {key: estimate(Panels(group)) for key, group in cohorts(full, main).items()}
    other["04"] = estimate(Panels(main, advance=True))
    other["05"] = estimate(Panels(main, swap=True))
    other["06a"] = estimate(panel, 3)
    other["06b"] = estimate(panel, 7)
    return dict(flow=flow, primary=primary, sensitivity=other)
