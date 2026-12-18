"""Rigorous verification of Jiewen Wang's m=7 witness from issue #2666."""

from pathlib import Path
import runpy
import sympy as sp
from flint import arb as A, ctx

data = runpy.run_path(str(Path(__file__).with_name("london.py")))
T, b, Y, slopes = (data[k] for k in ["T", "b", "Y", "slopes"])
ctx.prec = 112
coefs = "4.137346734637 -3.211254001193 3.542413039406 -0.794748274632 -1.056177124160 2.688818881404 -1.306299253815".split()
p = list(map(sp.Rational, coefs))
U = A("1.1")
J = U * A(".502769658581")
S = A(".85")
P = A.pi()
x = sp.Symbol("x")
g = sp.Poly(sum(q * sp.chebyshevt(2 * i + 1, x) for i, q in enumerate(p)), x)


def cv(q):
    return A(int(q.p)) / int(q.q)


def value(poly, t):
    v = A(0)
    for q in poly.all_coeffs():
        v = v * t + cv(q)
    return v


def isolated(poly):
    ans = []
    assert poly.eval(1) != 0
    for (left, h), m in poly.intervals(eps=sp.Rational(1, 10**26)):
        if h < 0 or left > 1:
            continue
        assert 0 <= left <= h < 1 and m == 1
        ans.append(cv(left).union(cv(h)))
    return ans


def extrema():
    ax = cv(g.eval(1))
    assert ax >= 4
    r0, r = isolated(g)
    assert r0.is_zero() and 0 < r < A(".5")
    extrema = isolated(g.diff())
    assert 0 < extrema[0] < r < extrema[1]
    vals = [abs(value(g, t)) for t in extrema] + [ax]
    assert A(".5") < vals[0] < 1 and all(v < 15 for v in vals) and max(vals) > 5
    s0 = abs(2 * cv(g.diff().eval(0)))
    s1 = abs(2 * (1 - r * r).sqrt() * value(g.diff(), r))
    k = A("9.074047957") * (700 * U * (1 / s0 + 2 / s1) + (s0 + 2 * s1) / (700 * U))
    assert 250 < k < 410
    print("positive root", r.str(14), "delta degrees", (r.asin() * 90 / P).str(12))
    print("interior extremal magnitudes then axial", [v.str(11) for v in vals])
    print("heat", k.str(12))
    return abs(k - 330) / 80


def probes():
    n = 2500
    h = A(1) / 4
    X = data["step"](h)
    assert len(X) == 121
    strip = A(".004")
    w = sum(abs(cv(v)) * ((2 * i + 1) * strip).sinh() for i, v in enumerate(p))
    assert w / (b * T[0]) < A("2.5") and 1 / (1 + A("2.5").cos()) < 6
    assert (w / (A("1.153852226") * J)) ** 2 / (P / 2) < 1
    err = 2 * 186 / ((2 * n * strip).exp() - 1)
    assert err < A(".000001")
    gv = [cv(q) for q in g.all_coeffs()]
    R = []
    for i in range(n):
        v = A(0)
        t = ((2 * i + 1) * P / (4 * n)).sin()
        for q in gv:
            v = v * t + q
        R.append(v * v)
    score = []
    for f, r in zip(
        [".5", 1, 2, 4, 6, 8, 10, 12],
        ".881 1.249 1.863 2.583 3.091 3.540 4.060 4.424".split(),
    ):
        d = 1 / (P * A(f) * (A("1.153852226") * J) ** 2)
        mean = sum((-d * w).exp() for w in R) / n + A(0, err.upper())
        G = A(".02511452055") * 700 / (2 * U * A("1.153852226")) * mean
        print("G", f, G.str(10))
        score.append(10 * abs(G / A(r) - 1))
    vals = []
    for t in T:
        c = 1 / (b * t) ** 2
        vals.append(sum(Y(c * r, h, X) for r in R) / n + A(0, err.upper()))
    for size, goal in [(7, ".47478"), (17, ".48227")]:
        d = sum(c * r for c, r in zip(slopes(size), vals))
        L = A(".02661332372") * 700 * J**2 * S**2 / (4 * A(2).log() * U * b) * d
        print("L", size, L.str(10))
        score.append(10 * abs(L / A(goal) - 1))
    return score


if __name__ == "__main__":
    assert __debug__
    vals = [extrema(), *probes()]
    assert len(vals) == 11 and all(v < A(".93") for v in vals)
    print("all eleven scores < 0.93")
