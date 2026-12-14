"""Integration tests. Only invented records in a temporary directory."""
from decimal import Decimal as D
import json, tempfile
from pathlib import Path
import numpy as np
import cohort as c
import estimates as e
import study1, study2
from run import environment, now

if not __debug__:
    raise RuntimeError("Tests require assertions enabled.")
print(now(), "synthetic test environment", environment())


def fake(spec, values):
    line = bytearray(b" " * (1979 if spec is c.LAB else 695))
    for k, v in values.items():
        if v is None:
            continue
        lo, hi, *_ = spec[k]
        raw = str(v).rjust(hi - lo + 1).encode("ascii")
        assert len(raw) == hi - lo + 1
        line[lo - 1 : hi] = raw
    return bytes(line) + b"\r\n"


for spec in (c.LAB, c.LABSE):
    for k, (i, j, code, lo, hi) in spec.items():
        for token in [None, code, ""]:
            assert c.decode(fake(spec, {k: token}), k, spec) is None
        for token in [lo, hi]:
            assert c.decode(fake(spec, {k: token}), k, spec) == D(str(token))
    for crp in (".21", ".30"):
        key = "CRP" if spec is c.LAB else "CRR"
        assert c.decode(fake(spec, {key: crp}), key, spec) == D(crp)
    try:
        c.decode(fake(spec, {"SEQN": "bad"}), "SEQN", spec)
    except ValueError:
        pass
    else:
        raise AssertionError("Bad token accepted")
assert c.decode(fake(c.LAB, {"CEPSI": "888.8"}), "CEPSI", c.LAB) == D("888.8")
assert [c.adult(m) for m in [239, 240, 1079, 1080, None]] == [
    False,
    True,
    True,
    False,
    False,
]
assert [c.in_window(m) for m in [6, 7, 30, 31, None]] == [
    False,
    True,
    True,
    False,
    False,
]
assert [c.fast({"PHPFAST": v, "PHRFAST": 8}) for v in [None, 7.99, 8]] == [
    None,
    False,
    True,
]
assert c.both(dict(PHPFAST=2, PHRFAST=8, MXPSESSR=None, MXRSESSR=1)) is None
assert c.unique([{"SEQN": i} for i in [None, 9, 9, 10]])[1] == dict(
    total=4, missing_id=1, duplicate_rows=2, unique_retained=1
)
print(
    "PASS all 28 field ranges, blanks, numeric missing tokens, age, interval, fasting and duplicate rules"
)

base = ["45", "80.0", "5", "0.21", "30", "90", "13", "70", "6"]


def mock(files):
    first, second = [], []
    for i, days in enumerate([0, 6, 14, 45, None, None]):
        a = dict(
            zip(c.KEYS[0], base),
            SEQN=100 - i,
            MXPAXTMR=600,
            HSSEX=1,
            DMARETHN=2,
            PHPFAST="8.00",
            MXPSESSR=2,
        )
        b = dict(
            zip(c.KEYS[1], base),
            SEQN=100 - i,
            MXPRDAYS=days,
            PHRFAST="8.00",
            MXRSESSR=2,
        )
        first.append(fake(c.LAB, a))
        second.append(fake(c.LABSE, b))
    for data, sp, f in zip([first, second], [c.LAB, c.LABSE], files):
        f.write_bytes(b"".join(data))
    return c.assemble(c.read(files[0], c.LAB), c.read(files[1], c.LABSE))


with tempfile.TemporaryDirectory() as folder:
    adults, full, main, flow = mock([Path(folder) / s for s in ("fakeA", "fakeB")])
checks = c.cohorts(full, main)
assert [len(main)] + [len(checks[x]) for x in ["03a", "03b", "03c"]] == [1, 6, 4, 2]
assert [q["SEQN"] for q in c.Panels(full).rows] == list(range(95, 101))
r = main[0]
for t in (0, 1):
    age, p, x = c.score(r, t)
    assert x[1] == 80.0 and round(p, 6) == 44.273128
    assert c.inputs(r, t, True)[3] == D(".15")
assert (
    c.score(r | {"CRR": D(".30")}, 1, swap=True)[1]
    == c.score(r | {"CRR": D(".30")}, 1)[1]
)
assert abs(c.score(r, 1, True)[0] - 50 - 14 / 365.25) < 1e-12
x = np.arange(801, dtype=np.float64) * 0.01 - 12
m = 1 - np.exp(-1.51714 * np.exp(x) / 0.0076927)
err = np.max(abs(141.5 + np.log(-0.00553 * np.log(1 - m)) / 0.09165 - c.stable(x)))
assert err < 1e-9 and np.isfinite(c.stable(np.array([-20.0, 0.0]))).all()
pan = c.Panels(
    [r, r | {"AMRSI": D(46)}, r | {"AMRSI": D(46), "SGRSI": D(7), "CRR": D(".4")}]
)
assert pan.compare(0)[0] == 0 and abs(pan.delta[1] + 0.0336 / 0.09165) < 1e-9
assert (abs(pan.contrib.sum(axis=1) - pan.delta) < 1e-9).all()
assert abs(c.Panels([r | {"AMPSI": D(46)}]).delta[0] + pan.delta[1]) < 1e-12
assert c.Panels([r]).exact_high(0, 0, 5)[0] < 0
print(
    "PASS actual parser, intervals 1/6/4/2, creatinine, score, decomposition and 801 direct comparisons. Max error",
    err,
)


def toy(scores):
    p = c.Panels([])
    p.rows = [None] * len(scores)
    p.p = np.array(scores, dtype=float)
    p.age = np.full_like(p.p, 50.0)
    p.delta = p.p[:, 1] - p.p[:, 0]
    return p


for k in (3, 5, 7):

    def neighbors(bound):
        return [
            np.nextafter(float(bound), -np.inf),
            float(bound),
            np.nextafter(float(bound), np.inf),
        ]

    assert (toy([(60, y) for y in neighbors(60 - k)]).compare(-k) <= 0).tolist() == [
        True,
        True,
        False,
    ]
    assert toy([(y, 60) for y in neighbors(50 + k)]).high(0, k).tolist() == [
        False,
        True,
        True,
    ]
t = toy([(60, 52), (53, 57), (56, 59), (49, 51)])
prior = e.rate(t.compare(-5) <= 0)
assert prior["k"] == 1 and prior["n"] == 4
result = study2.estimate(t, prior=prior)
assert [
    result[s]["value"] for s in ("forward", "reverse", "forward_minus_reverse")
] == [2.5, 3.5, -1.0]
assert [x["value"] for x in result["cells_P1_minus_P2"].values()] == [-3, 8, -4, -2]
for scores, want in [
    ([(56, 70), (60, 54)], [-4.0, 14.0]),
    ([(56, 57), (57, 56)], [0.0, 0.0]),
]:
    s = study2.estimate(toy(scores))
    assert [s["forward"]["value"], s["reverse"]["value"]] == want
idx = e.indices(4)
f = e.grouped(-t.delta, t.high(0, 5), idx)[1]
b = e.grouped(t.delta, t.high(1, 5), idx)[1]
for label, v, expected in [
    ("forward", f, (9322, -3.0, 8.0)),
    ("reverse", b, (9362, 3.0, 4.0)),
    ("forward_minus_reverse", f - b, (8728, -6.666667, 4.0)),
]:
    valid = v[np.isfinite(v)]
    ci = tuple(np.round(e.quantile(valid, [0.025, 0.975]), 6).tolist())
    assert (len(valid), *ci) == expected
    assert result[label]["bootstrap95"] is None and result[label]["valid"] == len(valid)
    print(
        "PASS", label, len(valid), "valid draws. Diagnostic endpoints", ci, "withheld"
    )
assert e.summary(1.0, np.ones(9500), 2)["potentially_unstable"]
assert e.summary(1.0, np.ones(9499), 40)["bootstrap95"] is None
assert e.summary(1.0, np.ones(10000), 1)["bootstrap95"] is None
assert e.proportion(0, 0)["pct"] is None
assert np.allclose(e.proportion(50, 1000)["wilson95"], [3.8, 6.5], atol=0.05)
assert e.newcombe(e.proportion(0, 10), e.proportion(0, 10))[0] < 0
assert e.newcombe(e.proportion(0, 0), e.proportion(1, 10)) is None
print(
    "PASS classification, fixed-age identity, example counts and means, sparse rules and score intervals"
)
s1 = study1.analyze(adults, full, main, flow)
assert s1["distribution"]["sample_sd"]["value"] is None
assert s1["changes"]["unchanged"]["k"] == 1
assert study2.analyze(full, main, flow, s1)["primary"]["prediction"] == "unassessable"
# Exercise both modules with larger, completely invented cohorts and nonempty groups.
demo = [
    r
    | dict(
        SEQN=300 + i,
        RWP=D([18, 13, 19, 12][i % 4]),
        RWR=D([13, 18, 19, 12][i % 4]),
        PHRFAST=None if i < 2 else D("8"),
    )
    for i in range(80)
]
s1 = study1.analyze(demo, demo, demo, {})
s2 = study2.analyze(demo, demo, {}, s1)
json.dumps([s1, s2], allow_nan=False)
assert s1["primary"]["k"] == 20 and s1["restricted"]["both"]["missing"] == 2
assert s2["primary"]["forward"]["valid"] == 10000
assert s2["primary"]["forward_secondary"]["rate_difference_pp"]["value"] == 50
assert s2["sensitivity"]["03c"]["forward"]["value"] is None
assert sum(s1["histogram"]["counts"]) == 80 and "<svg" in study1.draw_histogram(
    s1["histogram"]
)
print(
    "PASS end-to-end synthetic Study 1 and Study 2, including reconciliation, missing inputs and empty cohorts"
)
print(
    now(), "PASS all production tests. No participant records accessed in these tests."
)
