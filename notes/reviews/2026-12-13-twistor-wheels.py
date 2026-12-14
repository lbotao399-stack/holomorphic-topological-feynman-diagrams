"""Independent exact first-wheel channels by duality, Hermite systems and grounded trees."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
from math import comb, prod, factorial as fac, lcm
from pathlib import Path
import json, sys, runpy, argparse
import numpy as np
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
first = runpy.run_path(str(HERE / "2026-12-13-twistor-first.py"))


def dual(chains):
    edges = {
        i: tuple(sorted((c.vertices[0], c.vertices[-1]))) for i, c in enumerate(chains)
    }
    moves = []
    while True:
        degree = Counter(v for e in edges.values() for v in e)
        mid = next((j for j in sorted(degree, reverse=True) if degree[j] == 2), None)
        if mid is not None:
            a, b = [i for i in edges if mid in edges[i]]
            merged = tuple(sorted((sum(edges[a]) - mid, sum(edges[b]) - mid)))
            kind = False
        else:
            pair = next(
                (
                    e
                    for e, n in sorted(Counter(edges.values()).items(), reverse=True)
                    if n > 1
                ),
                None,
            )
            if pair is None:
                break
            a, b = [i for i in reversed(edges) if edges[i] == pair][:2]
            merged = pair
            kind = True
        assert merged[0] != merged[1]
        del edges[a], edges[b]
        edges[10 + len(moves)] = merged
        moves.append((kind, a, b))
    n = len(degree) - 1
    assert n in (4, 5) and len(edges) == 2 * n
    hub = max(degree, key=degree.get)
    assert degree[hub] == n
    rim = [max(v for v in degree if v != hub)]
    while len(rim) < n:
        v = rim[-1]
        rim.append(
            max(
                sum(e) - v
                for e in edges.values()
                if v in e and hub not in e and sum(e) - v not in rim
            )
        )
    index = {e: i for i, e in edges.items()}

    def slot(a, b):
        return index[tuple(sorted((a, b)))]

    return (
        moves,
        [slot(a, b) for a, b in zip(rim, rim[1:] + rim[:1])],
        [slot(hub, b) for b in rim[1:] + rim[:1]],
    )


@cache
def functional(h, r):
    # Principal part of s^2 prod(s^2-i^2)/(s-h)^r at h.
    poly = [2]
    for t in (h, h, *[h + j for j in range(-7, 8) if j]):
        poly = [t * poly[0]] + [a + t * b for a, b in zip(poly, poly[1:])] + [poly[-1]]
    W = [F(0)] * 10
    for i in range(r):
        a = F(poly[i], fac(16))
        W[r - i] += a
        W[0] -= a * sum(F(1, t ** (r - i)) for t in range(1, 8 - h))
    return W


@cache
def tensor():
    pos = list(product(range(8), range(1, 6)))
    table = []
    for a, k in pos:
        row = []
        for b, j in pos:
            W = functional(a - b, k + j - 1)
            t = (-1) ** j * comb(k + j - 2, k - 1)
            row.append([t * w for w in W])
        table.append(row)
    D = lcm(*(w.denominator for row in table for L in row for w in L))
    return D, np.array(
        [[[int(w * D) for w in L] for L in row] for row in table], dtype=object
    )


@cache
def evaluate(code):
    digits = []
    while code:
        code, r = divmod(code, 6)
        digits.append(r)
    assert 1 <= len(digits) <= 8 and digits[0]
    n = sum(digits)
    assert 9 < n <= 40
    keys = [(a, j) for a, v in enumerate(digits) for j in range(1, v + 1)]
    # Partial fractions of 1/P by matching the first n Laurent coefficients at infinity.
    matrix = fmpz_mat(
        [
            [comb(d, j - 1) * a ** (d - j + 1) if d >= j - 1 else 0 for a, j in keys]
            for d in range(n)
        ]
    )
    rhs = fmpz_mat(n, 1, [0] * (n - 1) + [1])
    v, t = matrix.solve(rhs).numer_denom()
    assert matrix * v == rhs * t
    D, T = tensor()
    idx = [5 * a + j - 1 for a, j in keys]
    # Contract all ten weights with a single dot product of the symmetric square.
    c = np.array(list(map(int, v.entries())), dtype=object)
    block = T[np.ix_(idx, idx)].reshape(n * n, 10)
    vals = np.outer(c, c).reshape(-1) @ block
    assert all(not vals[i] for i in [1, 2, 4, 6, 8, 9])
    return [F(int(vals[w]) * (-1) ** n, D * int(t) ** 2) for w in [0, 3, 5, 7]]


def scalar(x, moves, sp, rim):
    rows = list(x)
    gamma = np.array([0] + [fac(i) for i in range(8)], dtype=np.int64)
    factor = np.ones(x.shape[1], dtype=np.int64)
    for parallel, i, j in moves:
        a, b = rows[i], rows[j]
        if parallel:
            a, b = 9 - a, 9 - b
        assert (a + b).max() <= 8
        factor *= gamma[a] * gamma[b] * (5040 // gamma[a + b])
        rows.append(9 - a - b if parallel else a + b)
    S = [9 - rows[i] for i in sp]
    R = [9 - rows[i] for i in rim]
    edges = [np.zeros(len(factor), dtype=np.int64)]
    for s, r in zip(S[1:] + S[:1], R):
        edges.append(edges[-1] + s + r - 9)
    assert not edges.pop().any() and np.all(sum(R) > 9)
    lo = np.minimum.reduce(edges)
    mask = np.array([(6**k - 1) // 5 for k in range(9)])
    code = np.zeros(len(lo), dtype=np.int64)
    flip = code.copy()
    hi = np.maximum.reduce([a + b for a, b in zip(edges, R)])
    assert (hi - lo).max() <= 8
    for a, r in zip(edges, R):
        code += mask[a - lo + r] - mask[a - lo]
        flip += mask[hi - a] - mask[hi - a - r]
    key = np.minimum(code, flip)
    # Three independent machine factors, fused as Python integers only after collection.
    t = gamma[9 - S[0]].astype(object)
    for s in S[1:]:
        t *= gamma[9 - s]
    u = gamma[R[0]].astype(object)
    for r in R[1:]:
        u *= gamma[r]
    return key, t * u * factor


def integrate(G, A, chains, powers, m, h):
    moves, sp, rim = dual(chains)
    n = len(sp)
    slots = n - 1
    trees = list(first["transfers"](G, A, chains))
    raw = powers.T.copy()
    codes = set()
    for cuts, maps in trees:
        raw[list(cuts)] += 1
        assert raw.min() >= 1 and raw.max() <= 8
        key, _ = scalar(raw, moves, sp, rim)
        raw[list(cuts)] -= 1
        codes.update(map(int, np.unique(key)))
    print("Histograms", len(codes), file=sys.stderr, flush=True)
    table = {k: evaluate(k) for k in sorted(codes)}
    D = lcm(*(v.denominator for V in table.values() for v in V))
    T = np.array(
        [[int(w * D) for w in V[:slots]] for V in table.values()], dtype=object
    )
    lookup = np.full(6**8, -1, dtype=np.int32)
    lookup[list(table)] = np.arange(len(table))
    print("Begin contraction", file=sys.stderr, flush=True)
    Y = np.zeros((48, slots), dtype=object)
    B = np.zeros(slots, dtype=object)
    den = D * h["denominator"] * 5040 ** len(moves)
    for cuts, maps in trees:
        raw[list(cuts)] += 1
        key, factor = scalar(raw, moves, sp, rim)
        raw[list(cuts)] -= 1
        assert (lookup[key] >= 0).all()
        values = m.T @ (T[lookup[key]] * factor[:, None])
        B += values[0]
        Y += maps @ values

    def emit(L):
        return [str(F(int(v), den)) for v in L]

    return dict(
        histograms=len(table),
        cotrees=len(trees),
        bare=emit(B),
        all_currents=[[emit(V) for V in row] for row in Y.reshape(16, 3, slots)],
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("indices", nargs="+", type=int)
    args = parser.parse_args()
    cases = {
        i: (G, A)
        for f, i, G, A in first["complete"].input_cases()
        if f == "twistor" and i in args.indices
    }
    for i in args.indices:
        out = json.loads((args.archive / str(i) / "wheel.json").read_bytes())
        G, A = cases[i]
        chains, h, powers, m, g = first["read"](i, G, A, args.archive)
        assert h == out["header"] and out["terms"] == len(m) and out["index"] == i
        print("Geometry", i, len(m), file=sys.stderr, flush=True)
        result = integrate(G, A, chains, powers, m, h)
        assert result["cotrees"] == out["cotrees"]
        assert result["bare"] == out["bare"], (result["bare"], out["bare"])
        Y = result.pop("all_currents")
        assert Y == out["all_currents"]
        print(
            json.dumps(
                dict(
                    index=i,
                    geometry=g,
                    current_sha256=sha256(json.dumps(Y).encode()).hexdigest(),
                    **result
                )
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
