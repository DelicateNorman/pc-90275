"""Arb proof: root interval, speed limits, near-node polynomial and heat constraints."""

from math import prod
from flint import arb as A, ctx

ctx.prec = 128
ctx.threads = 1
PANEL = [
    ("0", "0.018", "79.46"),
    ("0.018", "0.0205", "85.22"),
    ("0.0205", "0.0217", "82.34"),
    ("0.0217", "0.25", "79.46"),
]
KNOTS = [
    [1570, 4190, 7020, 9200, 10000],
    [63, 1670, 4390, 7350, 10000],
    [68, 1770, 4700, 7900, 10000],
    [82, 2100, 5370, 8700, 10000],
    [100, 2500, 5900, 8900, 10000],
    [155, 3000, 6400, 9100, 10000],
    [260, 3700, 7000, 9000, 10000],
    [400, 4300, 7300, 9000, 10000],
    [580, 640, 5500, 8800, 10000],
    [590, 1200, 6100, 8950, 10000],
]


def prepare(knots):
    return [
        (t, [q for q in knots if q != t], 1 / prod(t - q for q in knots if q != t))
        for t in knots
    ]


def weight(other, z):
    return prod(z - q for q in other)


def bound(tab, left, h):
    r = left.union(h)
    root = (1 - r).sqrt()
    tot = A(0)
    for t, qs, c in tab:
        if t < left:
            b = 1 / (t.sqrt() * (left - t))
        elif t > h:
            b = 15 / (t.sqrt() * (t - h))
        else:
            return None
        v = c * (weight(qs, A(0)) + 4 * root * weight(qs, r) / 3)
        if not v <= 0:
            tot += v.abs_upper() * b
    return 2 * h * tot


def verify():
    assert A("9.074047957") * (A("44.984") + 9 / A("44.984")) > 410
    assert 770 * (1 + 2 / A(3).sqrt()) ** 2 / A("44.984") > A("79.46")
    assert A("85.22") * 11 < A("79.46") * A("11.8")
    assert A("82.34") * 11 < A("79.46") * A("11.4")
    tables = [prepare([A(x) / 10000 for x in row]) for row in KNOTS]

    def check(left, h, cap, depth):
        for tab in tables:
            t = bound(tab, left, h)
            if t is not None and t < cap:
                return 1
        if not depth:
            raise ValueError(left, h, cap)
        mid = (left + h) / 2
        return check(left, mid, cap, depth - 1) + check(mid, h, cap, depth - 1)

    for a, b, c in PANEL:
        print("R", a, b, "S <", c, "leaves", check(A(a), A(b), A(c), 20))


def relative():
    # Bounds for (Q(t)/Q(0)-1)/t, also applicable to a polynomial
    # with its value at 0 increased to 780 keeping other knots fixed.
    for row, side in [([0, 21, 51, 80, 100], 1), ([0, 34, 59, 86, 100], -1)]:
        tab = prepare([A(i) / 100 for i in row])
        for i in range(41):
            t = A(i).union(A(i + 1)) / 1000
            ans = A(0)
            for u, qs, c in tab:
                if u.is_zero():
                    # Horner for (prod(1-t/q)-1)/t
                    pol = A(0)
                    for q in qs:
                        pol = pol * (1 - t / q) - 1 / q
                    ans += pol
                else:
                    top = 15 / (780 * u.sqrt() * (u - A(".022")))
                    ans += (
                        c * prod(t - v for v in qs if not v.is_zero()) * A(0).union(top)
                    )
            if side == 1:
                assert ans < -5
            else:
                assert ans > -8
    assert 2 * A(".0217") * 780 * (1 + A(4) / 3) < A("79.46")
    assert A("79.46") / (1 + 4 * A(".91") * A(".982").sqrt() / 3) > A(36)
    print("Q(0)>780; 1-8t <= Q(t)/Q(0) <= 1-5t on [0,.041]; s0>36")


def curvature():
    r = A(".018").union(A(".0217"))
    t = r
    total = A(0)
    for u, qs, c in prepare([A(i) / 100 for i in [0, 34, 59, 86, 100]]):
        value = (
            A(1) if u.is_zero() else A(0).union(15 / (780 * u.sqrt() * (u - A(".022"))))
        )
        f, d, dd = A(1), A(0), A(0)
        for a in qs:
            f, d, dd = f * (t - a), d * (t - a) + f, dd * (t - a) + 2 * d
        total += value * c * (2 * d + (t - r) * dd)
    assert total < 0
    print("P''/Q(0) upper", total.upper())


if __name__ == "__main__":
    assert __debug__
    verify()
    relative()
    curvature()
