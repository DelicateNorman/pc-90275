"""Arb bounds for the angular London kernel. Temperatures as in #2666."""

from flint import arb as A, ctx

ctx.prec = 104
ctx.threads = 1
T = list(
    map(
        A,
        "1.79595 2.0409 2.24495 2.449 2.6121 2.81615 2.9793 3.0611 3.14295 3.4283 3.551 3.71415 3.9591 4.28585 4.6121 4.6121 4.898".split(),
    )
)
b = A(".08617333262")


def slopes(n):
    z = [w - sum(T[:n]) / n for w in T[:n]]
    return [x / sum(y * y for y in z) for x in z]


def step(length):
    return [(A(i) * length) ** 2 for i in range(int(30 / float(length)) + 1)]


def Y(r2, H, X):
    return H * (
        sum(1 / (((t + r2).sqrt()).cosh() + 1) for t in X)
        - 1 / (2 * (r2.sqrt().cosh() + 1))
    ) + A(0, A("1e-10"))


def idx(x):
    return int(x.floor().unique_fmpz())


def table():
    q = slopes(7)
    assert sum(abs(w) for w in q) < 3
    assert sum(abs(w) / (b * t) ** 2 for w, t in zip(q, T)) < 60
    H = A(1) / 4
    X = step(H)
    D = []
    for i in range(1201):
        z = A(i) / 400
        d = sum(w * Y((z / (b * t)) ** 2, H, X) for w, t in zip(q, T))
        D.append(max(0, idx((10**8 * (d - A(60) / (8 * 400**2))).lower())))
    return D


def verify():
    D = table()
    print("London7 floor table", sum(D), max(D))
    for left, right, umax, jmax in [(180, 205, 118, 89), (205, 217, 114, 84)]:
        ans = 1
        N = 1000
        for i in range(left, right):
            r = A(i).union(A(i + 1)) / 10000
            scale = (
                (18 * r.sqrt())
                .lower()
                .union((3 * A(3).sqrt() / 2 / (1 - 8 * r / 3)).upper())
            )
            zsum = 0
            for n in range(1320):
                z = A(n).union(A(n + 1)) / N
                t = r * z * z
                assert t < A(".041")
                ratio = (1 - 8 * t).lower().union((1 - 5 * t).upper())
                g = scale * z * abs(1 - z * z) * ratio
                lo = max(0, idx((400 * g).lower()))
                hi = idx((400 * g).upper()) + 1
                if n < N:
                    hi = min(400, hi)
                assert lo <= hi < len(D)
                zsum += min(D[lo : hi + 1])
            val = (2 * (A(i) / 10000).sqrt() / A.pi() * zsum / (10**8 * N)).lower()
            if val < ans:
                ans = val
        factor = A(".02661332372") * 700 * A(".85") ** 2 / (4 * A(2).log() * b)
        L = factor * (A(jmax) / 100) ** 2 / (A(umax) / 100) * ans
        print("R bin", left, right, "slope lower", ans, "L7 at excluded j", L)
        assert L > A(".47478") * A("1.1")


if __name__ == "__main__":
    assert __debug__
    verify()
