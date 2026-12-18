"""Alternative tree arithmetic: Python integers, direct grid scans, no LP."""

import json
from pathlib import Path
import runpy
from fractions import Fraction as Q

here = Path(__file__).parent / "submission"
f = runpy.run_path(str(here / "field.py"))
N, M, Z, H, D, B, K = [f[k] for k in "NMZHDBK"]
P, V = f["tables"]()
P = P.tolist()
V = V.tolist()


def minimum(r, a, b):
    return sum(x * (i if x > 0 else j) for x, i, j in zip(r, a, b))


def contract(A, lo, hi):
    for _ in range(7):
        a, b = lo.copy(), hi.copy()
        for row in A:
            slack = -minimum(row, lo, hi)
            if slack < 0:
                return None
            for i, c in enumerate(row):
                if c > 0:
                    b[i] = min(b[i], lo[i] + (slack + c - 1) // c)
                if c < 0:
                    a[i] = max(a[i], hi[i] - (slack - c - 1) // (-c))
        if any(x > y for x, y in zip(a, b)):
            return None
        lo, hi = a, b
    return lo, hi


def confirm(A, lo, hi, w):
    slopes, dual = w
    residual = [0] * 7
    if slopes is not None:
        for s, line in zip(slopes or [0] * N, P, strict=True):
            for i, v in enumerate(line):
                residual[i] += s * v
    for k, d in dual.items():
        assert d > 0
        for i, c in enumerate(A[int(k)]):
            residual[i] -= d * c
    support = minimum(residual, hi, lo)
    if slopes is None:
        assert support < 0
        return Q(0)
    const = 0
    for s, line in zip(slopes or [0] * N, P, strict=True):
        start = max(-K, (H * minimum(line, lo, hi)) // (Z * M))
        end = min(K, -((-H * minimum(line, hi, lo)) // (Z * M)))
        const += max(
            v - s * r * (B // (H * D))
            for r, v in enumerate(V[K + start : K + end + 1], start)
        )
    mean = Q(const, B * N) + Q(support, Z * M * N * D) + Q(50, 10**6)
    assert mean < Q(f["TARGET"], 10**6)
    return mean


def walk(A, a, b, t, leaves):
    box = contract(A, a, b)
    if box is None:
        assert t == []
        return
    a, b = box
    if len(t) == 2:
        leaves.append(confirm(A, a, b, t))
        return
    i, left, right = t
    m = (a[i] + b[i]) // 2
    assert a[i] < m < b[i]
    walk(A, a, b[:i] + [m] + b[i + 1 :], left, leaves)
    walk(A, a[:i] + [m] + a[i + 1 :], b, right, leaves)


def controls():
    grid, value = f["tables"]()
    e = f["Envelope"](value)
    for a, b, c in f["BOXES"]:
        mat = f["rows"](a, b)
        initial = f["box"](c)
        tree = json.loads((here / f"field-{a}.json").read_text())
        leaves = []
        walk(mat.tolist(), initial[0].tolist(), initial[1].tolist(), tree, leaves)
        print(
            a,
            len(leaves),
            "rational maximum",
            max(leaves),
            "decimal",
            float(max(leaves)),
            flush=True,
        )

        def change(t, mode):
            if len(t) == 3:
                return change(t[1], mode) or change(t[2], mode)
            if len(t) != 2:
                return False
            if mode == 0 and t[0] is None:
                t[1].clear()
                return True
            if mode == 1 and t[1] and t[0]:
                t[0] = [D] * N
                return True
            return False

        for mode in [0, 1]:
            bad = json.loads(json.dumps(tree))
            assert change(bad, mode)
            try:
                f["replay"](bad, mat, initial, grid, e)
            except AssertionError:
                continue
            raise RuntimeError("unexpected acceptance")
        print("empty infeasibility multiplier and false slopes rejected")


if __name__ == "__main__":
    assert __debug__
    controls()
