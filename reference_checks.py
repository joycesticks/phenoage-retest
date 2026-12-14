"""Study 2 | Independent numerical checks for the revised PhenoAge protocol.

Run with Python 3.12 and NumPy 2.3.5, using python3 PhenoAge-Study-2-Checks.py.
All examples are invented. There is no file or network input. This is a reference
for the analyst implementing the preregistration. The final cohort and analysis
pipeline must independently pass the checks before participant records are accessed.
"""
from decimal import Decimal as D
from itertools import product
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O so that the checks are active.")


# A fixed chronological age isolates the threshold-selection identity.
def summarize(pairs, age=50, margin=5):
    """Return forward and reverse means and the four fixed-orientation cell summaries."""
    a, b = np.array(pairs, dtype=float).T
    h1 = a - age >= margin
    h2 = b - age >= margin
    d = a - b

    def mean(x):
        return float(np.mean(x)) if len(x) else None

    cell = [
        (int(m.sum()), mean(d[m])) for m in (h1 & h2, h1 & ~h2, ~h1 & h2, ~h1 & ~h2)
    ]
    assert np.isclose(d[h1].sum() - d[h2].sum(), abs(d[h1 ^ h2]).sum())
    assert len(a) == h1.sum() + (~h1).sum()
    assert ((b - a) <= -5).sum() == (d[h1] >= 5).sum() + (d[~h1] >= 5).sum()
    return (mean(d[h1]), mean(-d[h2])), cell


# Scores only in these examples, with the identifier given by position + 1.
toy = [(60, 52), (53, 57), (56, 59), (49, 51)]
assert summarize(toy) == ((2.5, 3.5), [(1, -3), (1, 8), (1, -4), (1, -2)])
assert summarize([(56, 70), (60, 54)])[0] == (-4, 14)
assert summarize([(56, 57), (57, 56)])[0] == (0, 0)
for k in (3, 5, 7):
    for nums in product([49, 53, 55, 56, 57, 65], repeat=4):
        f, r = summarize([nums[:2], nums[2:]], margin=k)[0]
        assert f is None or r is None or not (f < 0 and r < 0)
print("3,888 two-person scenarios plus worked examples pass")
# Interval, fasting and eligibility checks.
days = [0, 6, 14, 45, None, None]
assert [
    sum(d is not None and 7 <= d <= 30 for d in days),
    len(days),
    sum(d is not None for d in days),
    days.count(None),
] == [1, 6, 4, 2]
assert [240 <= v < 1080 for v in [239, 240, 1079, 1080]] == [False, True, True, False]
assert [7 <= v <= 30 for v in [6, 7, 30, 31]] == [False, True, True, False]


def fasting(f, g):
    return f is not None and g is not None and min(f, g) >= 8


assert [fasting(k, 8) for k in [None, 7.99, 8.00]] == [False, False, True]
# Preserve the exact binary values of the synthetic adjacent floats.
for threshold in (3, 5, 7):
    boundary = float(50 + threshold)
    observed = [
        np.nextafter(boundary, -np.inf),
        boundary,
        np.nextafter(boundary, np.inf),
    ]
    assert [D.from_float(float(z)) - D(50) >= D(threshold) for z in observed] == [
        False,
        True,
        True,
    ]
fix = np.array([(np.nextafter(55.0, -np.inf)), 55.0, np.nextafter(55.0, np.inf)])
assert [D(60) - D.from_float(v) >= D(5) for v in fix] == [True, True, False]
assert [D.from_float(v) - D(50) >= D(5) for v in fix] == [False, True, True]
# The protocol's 1-based inclusive offsets, and field-specific numeric missing strings.
FIELDS = {
    "LAB.SEQN": (1, 5, None),
    "LABSE.SEQN": (1, 5, None),
    "LAB.MXPAXTMR": (1236, 1239, None),
    "LAB.HSSEX": (15, 15, None),
    "LAB.DMARETHN": (12, 12, None),
    "LABSE.MXPRDAYS": (9, 10, None),
    "LAB.MXPSESSR": (1234, 1234, None),
    "LABSE.MXRSESSR": (6, 6, None),
    "LAB.PHPFAST": (1263, 1267, "88888"),
    "LABSE.PHRFAST": (28, 32, "88888"),
    "LAB.AMPSI": (1849, 1851, "888"),
    "LABSE.AMRSI": (580, 581, None),
    "LAB.CEPSI": (1788, 1793, "888888"),
    "LABSE.CERSI": (526, 530, None),
    "LAB.SGPSI": (1761, 1765, "88888"),
    "LABSE.SGRSI": (502, 506, None),
    "LAB.CRP": (1667, 1671, "88888"),
    "LABSE.CRR": (419, 422, "8888"),
    "LAB.LMPPCNT": (1283, 1287, "88888"),
    "LABSE.LMRPCNT": (48, 52, "88888"),
    "LAB.MVPSI": (1340, 1344, "88888"),
    "LABSE.MVRSI": (104, 108, "88888"),
    "LAB.RWP": (1360, 1364, "88888"),
    "LABSE.RWR": (124, 128, "88888"),
    "LAB.APPSI": (1835, 1838, "8888"),
    "LABSE.APRSI": (569, 571, None),
    "LAB.WCPSI": (1278, 1282, "88888"),
    "LABSE.WCRSI": (43, 47, "88888"),
}


def synthetic_field(key, token):
    left, right, missing = FIELDS[key]
    width = right - left + 1
    assert len(token) <= width
    # Adjacent separators make off-by-one errors visible.
    fake = (b"#" * (left - 1)) + token.rjust(width).encode("ascii") + b"#"
    raw = fake[left - 1 : right].strip().decode("ascii")
    if not raw or raw == missing:
        return None
    return D(raw)


for key, (_, _, missing) in FIELDS.items():
    assert synthetic_field(key, "") is None
    if missing:
        assert synthetic_field(key, missing) is None
for name in ("LAB.CEPSI", "LABSE.CERSI"):
    assert synthetic_field(name, "80.0") == D("80.0")
for name in ("LAB.CRP", "LABSE.CRR"):
    assert synthetic_field(name, "0.21") == D("0.21")
    assert synthetic_field(name, "0.30") == D("0.30")
assert synthetic_field("LABSE.MXRSESSR", "2") == 2
assert synthetic_field("LAB.MXPSESSR", "2") == 2
assert synthetic_field("LABSE.MXPRDAYS", "00") == 0
assert synthetic_field("LAB.PHPFAST", "8.00") == 8
assert synthetic_field("LABSE.PHRFAST", "7.99") < 8
assert synthetic_field("LAB.CEPSI", "888.8") == D("888.8")
print(
    "All",
    len(FIELDS),
    "blank fields and their prespecified numeric missing codes pass.",
)

# Compare the 2019 corrected direct equation with the computationally stable form.
X = np.arange(801, dtype="float64") * 0.01 - 12


def stable(x):
    return 141.50 + (x + np.log(0.00553 * 1.51714 / 0.0076927)) / 0.09165


m = 1 - np.exp(-1.51714 * np.exp(X) / 0.0076927)
direct = 141.50 + np.log(-0.00553 * np.log(1 - m)) / 0.09165
err = abs(stable(X) - direct).max()
assert err < 1e-9 and np.isfinite(stable([-20, 0])).all()
coeff = np.array(
    [-0.0336, 0.0095, 0.1953, 0.0954, -0.012, 0.0268, 0.3306, 0.00188, 0.0554]
)


def score(crp=0.21, albumin=45):
    vals = [albumin, 80, 5, np.log(crp), 30, 90, 13, 70, 6]
    return stable(-19.907 + 0.0804 * 50 + np.dot(coeff, vals))


assert round(score(), 6) == 44.273128 and score(0.30) > score(0.21)
assert abs(score(albumin=46) - score() + 0.0336 / 0.09165) < 1e-9
print("scoring, selected cutoffs and eligibility cases pass. maximum direct error", err)
# An independent scalar implementation of the joint bootstrap for invented A–D.
rng = np.random.Generator(np.random.PCG64(20261213))
draws = rng.integers(0, 4, size=(10000, 4), dtype=np.int64)
b = np.array([summarize([toy[i] for i in ix])[0] for ix in draws], float)
for arr, expected in zip(
    [b[:, 0], b[:, 1], b[:, 0] - b[:, 1]],
    [(9322, -3, 8), (9362, 3, 4), (8728, -6.666667, 4)],
):
    v = arr[np.isfinite(arr)]
    result = (
        len(v),
        *np.round(np.quantile(v, [0.025, 0.975], method="linear"), 6).tolist(),
    )
    assert result == expected and len(v) < 9500
    print("valid count and diagnostic quantiles", result)
print("All three diagnostic intervals must be withheld because valid draws < 9,500.")


# Supplementary score intervals apply only to disjoint groups in one direction.
def wilson(k, n):
    if n == 0:
        return None
    z = 1.959963984540054
    rate = k / n
    denom = 1 + z * z / n
    center = (rate + z * z / (2 * n)) / denom
    half = z * np.sqrt(rate * (1 - rate) / n + z * z / (4 * n * n)) / denom
    return max(0, center - half), min(1, center + half)


def difference(k1, n1, k2, n2):
    if not n1 or not n2:
        return None
    a, b = k1 / n1, k2 / n2
    l1, u1 = wilson(k1, n1)
    l2, u2 = wilson(k2, n2)
    return (
        100 * (a - b - np.hypot(a - l1, u2 - b)),
        100 * (a - b + np.hypot(u1 - a, b - l2)),
    )


assert np.allclose(wilson(50, 1000), [0.038, 0.065], atol=0.0005)
assert wilson(0, 0) is None and difference(0, 0, 1, 5) is None
assert difference(0, 10, 0, 10)[0] < 0 < difference(0, 10, 0, 10)[1]
assert np.allclose(difference(1, 2, 2, 7), -np.array(difference(2, 7, 1, 2))[::-1])
print("Score interval edge cases pass. NumPy", np.__version__)
