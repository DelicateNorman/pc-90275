"""Generate witness trees. Only the integer replay in submission/field.py is needed."""

from submission.field import (
    N,
    D,
    M,
    B,
    Z,
    H,
    TARGET,
    Envelope,
    BOXES,
    rows,
    tables,
    tighten,
    indices,
    upper,
    box,
    bisect,
)
import json
import warnings
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, OptimizeWarning

warnings.filterwarnings("ignore", category=OptimizeWarning)
coef = np.pi * 1.153852226**2
C = 0.64


def pot(x):
    return np.exp(-x * x / (coef * 12)) - C * np.exp(-x * x / coef)


def deriv(x):
    return (C * np.exp(-x * x / coef) - np.exp(-x * x / (coef * 12)) / 12) * (
        2 * x / coef
    )


def slopes(samples, x, left, h):
    s = (pot(h) - pot(left)) / np.maximum(h - left, 1e-10)
    t = deriv(x)
    xx, vv = samples

    def test(z):
        return (vv - z * xx).max(axis=0) + z * x

    z = np.where(test(s) < test(t), s, t)
    return np.rint(z * D).clip(-D, D).astype(np.int64)


def generate(A, root, P, E):
    G = P.astype(float) / M
    absG = abs(G)
    ns = [0, 0, 0, 0]

    def solve(lo, hi, depth=0):
        ns[0] += 1
        ns[1] = max(ns[1], depth)
        if ns[0] % 300 == 0:
            print("nodes", ns, flush=True)
        if ns[0] > 6000:
            raise RuntimeError("tree budget")
        t = tighten(A, lo, hi)
        if t is None:
            return []
        lo, hi = t
        mid = (lo + hi) / (2 * Z)
        radius = (hi - lo) / (2 * Z)
        left, h = indices(P, lo, hi)
        left, h = left / H, h / H
        vals = E.upper(
            np.rint(left * H).astype(np.int64),
            np.rint(h * H).astype(np.int64),
            np.zeros(N, dtype=np.int64),
        )
        if vals.mean() / B < (TARGET - 50) / 1e6:
            ns[2] += 1
            return [[], {}]
        test = mid
        samp = left + (h - left) * np.arange(25)[:, None] / 24
        data = (samp, pot(samp))
        bounds = np.column_stack([lo, hi]) / Z
        for _ in range(3):
            s = slopes(data, G @ test, left, h)
            d = s.tolist()
            if upper(A, lo, hi, P, E, d, {}) < 0:
                return [d, {}]
            result = linprog(
                -s @ G / (N * D),
                A_ub=A / M,
                b_ub=np.zeros(len(A)),
                bounds=bounds,
                method="highs-ds",
                options={"threads": 1},
            )
            if not result.success:
                obj = [0] * 7 + [1]
                sol = linprog(
                    obj,
                    A_ub=np.c_[A / M, -np.ones(len(A))],
                    b_ub=np.zeros(len(A)),
                    bounds=[*bounds, (None, None)],
                    options={"threads": 1},
                )
                dual = {
                    str(k): round(float(a) * 10**12)
                    for k, a in enumerate(-sol.ineqlin.marginals)
                    if a > 1e-11
                }
                if upper(A, lo, hi, P, E, None, dual) < 0:
                    return [None, dual]
                break
            dual = {
                str(k): round(float(a) * N * D)
                for k, a in enumerate(-result.ineqlin.marginals)
                if a * N * D > 0.5
            }
            if upper(A, lo, hi, P, E, d, dual) < 0:
                ns[3] += 1
                return [d, dual]
            test = result.x
        i = int(np.argmax(radius * (np.maximum(abs(deriv(G @ mid)), 0.035) @ absG)))
        if depth > 50 or hi[i] - lo[i] < 2:
            raise ValueError(lo, hi, (pot(G @ test).mean() - TARGET / 1e6))
        p, q = bisect(lo, hi, i)
        return [i, solve(*p, depth + 1), solve(*q, depth + 1)]

    tree = solve(*root)
    print("total/depth/range/dual", ns, flush=True)
    return tree


if __name__ == "__main__":
    P, V = tables()
    E = Envelope(V)
    for a, b, c in BOXES:
        tree = generate(rows(a, b), box(c), P, E)
        Path(f"submission/field-{a}.json").write_text(
            json.dumps(tree, separators=(",", ":")) + "\n"
        )
