"""Independent of any optimizer. Integer replay of six-harmonic exclusions."""

from flint import arb as A, ctx
from math import prod
from pathlib import Path
import json
import numpy as np

ctx.prec = 144
ctx.threads = 1
N = 1024  # half of a period
Z = 10**5  # box scale
M = 10**7  # linear form scale
D = 2048  # slope scale
H = 64  # table grid
B = 2**28  # table value scale
K = 46 * H
ONE = A(1)
PI = A.pi()
C = A(64) / 100
factor = A(".02511452055") * 700 / (2 * A("1.153852226"))
coef = PI * A("1.153852226") ** 2


# Strict lower bound on the required mean, in units of 1e-6.
def floor(x):
    return int(x.lower().floor().unique_fmpz())


TARGET = floor(
    (A("4.424") * 9 / 10 - C * A("1.249") * 11 / 10) * 11 / 10 / factor * 10**6
)
BOXES = [(180, 205, 89), (205, 217, 84)]  # R ends /1e4, j upper /100
U = [A(i) / 10000 for i in (66, 1720, 4700, 7350, 9400, 10000)]
base = []
for i, t in enumerate(U):
    q = U[:i] + U[i + 1 :]
    base.append((q, (-1 if not i else 1) / (t.sqrt() * prod(t - r for r in q))))


def row(x):
    return [c * prod(x - u for u in q) for q, c in base]


def drow(x):
    return [
        c * sum(prod(x - u for u in q[:i] + q[i + 1 :]) for i in range(5))
        for q, c in base
    ]


def vec(x):
    return [x.sqrt() * a for a in row(x)]


def mul(a, k):
    return [k * t for t in a]


def dot(a, b):
    return sum(int(x) * int(y) for x, y in zip(a, b, strict=True))


def rows(a, b):
    left = A(a) / 10000
    h = A(b) / 10000
    signs = []
    X = [(PI * i / 200).sin() ** 2 for i in range(1, 101)]
    X += [A(i) / 10000 for i in (60, 63, 69, 72)] + U
    z0 = mul(row(A(0)), -2)
    F = [vec(x) for x in X]
    signs = [w + [-15] for w in F]
    signs.extend(mul(w, -1) + [0 if x > A(".022") else -1] for x, w in zip(X, F))
    signs[-1][-1] = 4
    S = [
        x + 8 * (1 - left).sqrt() * (left * y - z) / 3
        for x, y, z in zip(z0, drow(left), row(left))
    ]
    signs += [
        mul(z0, -1) + [36],
        mul(S, -1) + [A("79.46")],
        row(left) + [0],
        mul(row(h), -1) + [0],
    ]
    # Helpful positive combinations eliminate the first variable.
    extra = []
    for first in signs[-3:]:
        for second in signs:
            if first[0] * second[0] < 0 and abs(second[0]) > 1:
                extra.append(
                    [
                        q * abs(second[0]) + t * abs(first[0])
                        for q, t in zip(first, second)
                    ]
                )
    mat = []
    for r in signs + extra:
        norm = max(abs(float(w)) for w in r)
        if norm < 1e-6:
            continue
        # Norm only chooses a positive common divisor.
        weight = A(max(1, int(norm * 1000))) / 1000
        mat.append([floor(A(t) * M / weight) for t in r])
    arr = np.asarray(mat, dtype=np.int64)
    assert np.max(np.abs(arr)) <= 2 * M
    return arr


def tables():
    # Complex strip bound, then error budget for linear form rounding and interpolation.
    assert coef > 4
    u = A(".016")
    assert (A(1500) / 33 * (11 * u).sinh()) ** 2 / coef < 16
    assert 2 * (1 + C) * A(16).exp() / ((2 * N * u).exp() - 1) < A(".000001")
    assert 2 * (C + ONE / 12) / coef < A(".36")
    assert A(".000001") + A(6) * 46 / M + A(".36") / (8 * H**2) < A(".00005")
    values = []
    for r in range(-K, K + 1):
        e = -((A(r) / H) ** 2) / coef
        values.append(-floor(-B * ((e / 12).exp() - C * e.exp())))
    grid = []
    for i in range(N):
        t = (PI * (2 * i + 1) / (4 * N)).sin() ** 2
        pp = vec(t)
        line = [floor(w * M) for w in pp]
        assert all(abs(w * M - a) < 1 for w, a in zip(pp, line))
        grid.append(line + [0])
    P = np.array(grid, dtype=np.int64)
    assert abs(P).max() <= 2 * M
    return P, np.array(values, dtype=np.int64)


class Envelope:
    """A linear form at a table point has a maximum at an end or a local maximum."""

    def __init__(self, values):
        self.values = values
        maxima = [[] for _ in range(2 * D + 1)]
        assert B % (H * D) == 0 and abs(values).max() < 2 * B
        self.unit = B // (H * D)
        diff = np.diff(values)
        for k in range(1, len(values) - 1):
            if diff[k - 1] <= diff[k]:
                continue
            for slope in range(
                max(-D, -(-diff[k] // self.unit)),
                min(D, (diff[k - 1] - 1) // self.unit) + 1,
            ):
                if slope != 0:
                    maxima[slope + D].append(k - K)
        # For zero slope use one end of each plateau between a rise and a fall.
        active = np.flatnonzero(diff)
        for i, j in zip(active, active[1:]):
            if diff[i] > 0 > diff[j]:
                maxima[D].append(int(i) + 1 - K)
        m = max(map(len, maxima))
        self.cols = np.array(
            [a + [K + 1] * (m - len(a)) for a in maxima], dtype=np.int64
        ).T

    def upper(self, left, h, d):
        def v(r):
            return self.values[r + K] - d * r * self.unit

        m = np.maximum(v(left), v(h))
        for row_ in self.cols:
            r = np.clip(row_[d + D], left, h)
            m = np.maximum(m, v(r))
        return m


def box(top):
    return np.array([0] * 6 + [100 * Z // top], dtype=np.int64), np.array(
        [303031] + [46 * Z] * 5 + [303031], dtype=np.int64
    )


def bisect(lo, hi, k):
    assert type(k) is int and 0 <= k < 7
    mid = (lo[k] + hi[k]) // 2
    assert lo[k] < mid < hi[k]
    t = lo.copy()
    u = hi.copy()
    t[k] = u[k] = mid
    return (lo, u), (t, hi)


def tighten(A, lo, hi):
    assert np.all(0 <= lo) and np.all(lo <= hi) and np.all(hi <= 46 * Z)
    pos = A.clip(min=0)
    neg = A.clip(max=0)
    for _ in range(7):
        slack = -pos @ lo - neg @ hi
        if slack.min() < 0:
            return None
        # Use outward rounding here (boxes enclose real vectors).
        gap = -((-slack[:, None]) // np.maximum(abs(A), 1))
        p = np.where(A > 0, gap, 46 * Z).min(axis=0)
        q = np.where(A < 0, gap, 46 * Z).min(axis=0)
        left = np.maximum(lo, hi - q)
        u = np.minimum(hi, lo + p)
        if np.any(left > u):
            return None
        if np.array_equal(lo, left) and np.array_equal(hi, u):
            break
        lo, hi = left, u
    return lo, hi


def indices(P, lo, hi):
    p = P.clip(min=0)
    n = P.clip(max=0)
    left = ((p @ lo + n @ hi) * H) // (M * Z)
    h = -((-(p @ hi + n @ lo) * H) // (M * Z))
    return left.clip(-K, K), h.clip(-K, K)


def upper(A, lo, hi, P, envelope, slopes, dual):
    # Compute a rational upper numerator. The LP multipliers need
    # no optimality or exact equality: price their residual on the box.
    assert isinstance(dual, dict)
    v = [0] * 7
    for k, m in dual.items():
        assert 0 <= int(k) < len(A) and type(m) is int and 0 < m < 10**20
        for i in range(7):
            v[i] -= m * int(A[int(k), i])
    if slopes is None:
        return sum(x * int(h if x >= 0 else left) for x, left, h in zip(v, lo, hi))
    assert len(slopes) == N and all(type(d) is int and -D <= d <= D for d in slopes)
    d = np.array(slopes, dtype=np.int64)
    left, h = indices(P, lo, hi)
    assert np.all(left <= h)
    intercept = int(envelope.upper(left, h, d).sum())
    v = [x + int(y) for x, y in zip(v, d @ P)]
    support = sum(x * int(u if x >= 0 else t) for x, t, u in zip(v, lo, hi))
    # Divide this numerator by B*D*M*N*Z*10^6 for the mean
    # upper bound (including errors) minus the required mean.
    return (intercept * D * M * Z + B * support) * 10**6 - (
        TARGET - 50
    ) * B * D * M * N * Z


def replay(tree, A, initial, P, E):
    stats = [0] * 5
    worst = 0

    def visit(t, lo, hi, depth):
        nonlocal worst
        assert type(t) is list and depth <= 100
        stats[0] += 1
        stats[1] = max(stats[1], depth)
        lim = tighten(A, lo, hi)
        if lim is None:
            stats[2] += 1
            return
        lo, hi = lim
        if len(t) == 3:
            k, u, v = t
            first, second = bisect(lo, hi, k)
            visit(u, *first, depth + 1)
            visit(v, *second, depth + 1)
            return
        assert len(t) == 2
        s, d = t
        if s == []:
            s = [0] * N
        result = upper(A, lo, hi, P, E, s, d)
        assert result < 0
        if s is None:
            stats[3] += 1
        else:
            stats[4] += 1
            denom = B * D * M * N * Z
            worst = max(worst, TARGET - ((-result) // denom))

    visit(tree, *initial, 0)
    return stats, worst


if __name__ == "__main__":
    assert __debug__
    P, V = tables()
    E = Envelope(V)
    print("required (millionths)", TARGET)
    for a, b, c in BOXES:
        tree = json.loads(Path(__file__).with_name(f"field-{a}.json").read_text())
        stats, worst = replay(tree, rows(a, b), box(c), P, E)
        print(
            a,
            b,
            "nodes depth empty LP-infeasible upper-bound",
            stats,
            "ceil upper (millionths)",
            worst,
        )
