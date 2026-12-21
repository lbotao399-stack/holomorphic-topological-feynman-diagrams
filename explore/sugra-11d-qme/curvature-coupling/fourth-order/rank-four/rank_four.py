"""Exact rank-four restriction of the calibrated fourth coefficient."""

import json
import operator
import random
import subprocess
import tempfile
from collections import Counter
from fractions import Fraction
from functools import lru_cache, reduce
from itertools import combinations, permutations
from math import factorial, prod
from pathlib import Path

import flint

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "ninth.json").read_text())


def partitions(n, low=1):
    if n == 0:
        yield ()
    for r in range(low, n + 1):
        for t in partitions(n - r, r):
            yield (r, *t)


def order(part):
    return prod(factorial(k) * j**k for j, k in Counter(part).items())


def full(n, m):
    dim = 0
    for part in partitions(n):
        h = [1] + [0] * (m + 3)
        for j in part:
            for i in range(j, len(h)):
                h[i] += h[i - j]
        for i in range(len(h) - 1, 0, -1):
            h[i] -= h[i - 1]
        mat = flint.fmpz_mat(
            [
                [h[m - i + j] if m - i + j >= 0 else 0 for j in range(4)]
                for i in range(4)
            ]
        )
        dim += Fraction(int(mat.det()), order(part))
    return dim


def trunc(n, m):
    # Monomial letters in 4 variables, of degree at least 2.
    # Recurrence via summing multisets of n letters truncated at degree 4*m.
    cap = m + 3
    # Average over cycles via F=sum_{r>=1} z^r product_i (1-x_i^r)^-1 - 1 - sum_i x_i^r
    # weight spaces obtained by symmetric powers, updates by prefix sums.
    import numpy as np

    shape = (cap + 1,) * 4
    vals = [np.zeros(shape, dtype="object")]
    vals[0][0, 0, 0, 0] = 1
    for k in range(1, n + 1):
        acc = np.zeros(shape, dtype="object")
        for r in range(1, k + 1):
            a = vals[k - r]
            t = a.copy()
            acc -= a
            for j in range(4):
                if r > cap:
                    continue
                src = [slice(None)] * 4
                tgt = src.copy()
                src[j] = slice(None, -r)
                tgt[j] = slice(r, None)
                acc[tuple(tgt)] -= a[tuple(src)]
                for l in range(r, cap + 1):
                    src[j] = l - r
                    tgt[j] = l
                    t[tuple(tgt)] += t[tuple(src)]
            acc += t
        assert (acc % k == 0).all()
        vals.append(acc // k)
    acc = vals[-1]
    result = []
    for a in (acc, acc.copy()):
        if result:
            for j in range(4):
                src = [slice(None)] * 4
                tgt = src.copy()
                src[j] = slice(None, -1)
                tgt[j] = slice(1, None)
                a[tuple(tgt)] -= a[tuple(src)]
        d = 0
        for p in permutations(range(4)):
            idx = tuple(m - i + p[i] for i in range(4))
            if min(idx) < 0:
                continue
            d += (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :]) * int(
                a[idx]
            )
        result.append(d)
    return result


def dimensions():
    for n, a, b, c in ((7, 4, 2, 1), (9, 79, 33, 10), (11, 4136, 1256, 223)):
        m = n - 3
        assert full(n, m) == a and trunc(n, m) == [b, c]
        print(
            "arity",
            n,
            "all balanced",
            a,
            "two derivatives before balance",
            b,
            "balanced",
            c,
        )


def plus(zz):
    return tuple(map(sum, zip(*zz)))


def minus(p):
    return tuple(-z for z in p)


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


@lru_cache(maxsize=32768)
def det(u):
    return int(flint.fmpz_mat(u).det())


def opposite(total, A):
    return tuple(i for i in range(total) if i not in A)


def subs(waves, A):
    return tuple(waves[i] for i in A)


@lru_cache(maxsize=32768)
def J(p):
    assert len(p) == 5 and not any(plus(p))
    return det(p[:4]) ** 2


def kernel7():
    pairs = []
    for h in range(7):
        other = tuple(i for i in range(7) if i != h)
        for A in combinations(other, 3):
            if A[0] != other[0]:
                continue
            B = tuple(i for i in other if i not in A)
            pairs.append((tuple(sorted((h, *A))), tuple(sorted((h, *B)))))
    return tuple(pairs)


PAIRS7 = kernel7()


@lru_cache(maxsize=32768)
def K0(p):
    assert len(p) == 7 and not any(plus(p))
    return sum((det(subs(p, A)) * det(subs(p, B))) ** 2 for A, B in PAIRS7)


def merges(p):
    for i, j in combinations(range(len(p)), 2):
        r = plus((p[i], p[j]))
        args = tuple(sorted((*subs(p, opposite(len(p), (i, j))), r)))
        yield i, j, args


def bracket(p, m, L, R):
    out = [[0] * 4 for _ in p]
    for A in combinations(range(len(p)), m - 1):
        a = subs(p, A)
        b = subs(p, opposite(len(p), A))
        k = plus(a)
        l = L(tuple(sorted((*a, minus(k)))))
        r = R(tuple(sorted((*b, k))))
        lr = l * r
        for i in A:
            for j in range(4):
                out[i][j] += k[j] * lr
    return out


def derivative(p, L):
    out = [[0] * 4 for _ in p]
    for i, j, x in merges(p):
        z = L(x)
        for t in range(4):
            out[i][t] += z * p[j][t]
            out[j][t] += z * p[i][t]
    return out


def modulo(p, D):
    # Remove the common covector and each p_i line. First two nonparallel.
    # d_0 - d_1 = h_0 p_0 - h_1 p_1.
    a, b = next(
        (i, j)
        for i, j in combinations(range(4), 2)
        if p[0][i] * p[1][j] != p[1][i] * p[0][j]
    )
    h = Fraction(
        (D[0][a] - D[1][a]) * p[1][b] - (D[0][b] - D[1][b]) * p[1][a],
        p[0][a] * p[1][b] - p[1][a] * p[0][b],
    )
    c = [D[0][j] - h * p[0][j] for j in range(4)]
    return [
        (D[i][j] - c[j]) * x[k] - (D[i][k] - c[k]) * x[j]
        for i, x in enumerate(p)
        for j, k in combinations(range(4), 2)
    ]


def points(N, seed, r=2):
    rng = random.Random(seed)
    while True:
        p = [tuple(rng.randrange(-r, r + 1) for j in range(4)) for i in range(N - 1)]
        p.append(minus(plus(p)))
        if (
            all(any(v) for v in p)
            and flint.fmpz_mat(p[:2]).rank() == 2
            and flint.fmpz_mat(p).rank() == 4
        ):
            return tuple(p)


def evaluate(waves, D):
    us = tuple(tuple(x[1][:4]) for x in waves[:5])
    return -sum(
        (-1) ** i * det(tuple(us[j] for j in range(5) if j != i)) * dot(D[i], us[i])
        for i in range(5)
    )


def seventh():
    for seed in [17, 99, 175]:
        p = points(8, seed)
        g = modulo(p, derivative(p, K0))
        f = modulo(p, bracket(p, 5, J, J))
        assert any(g) and all(x + 5 * y == 0 for x, y in zip(g, f))
    print("arity 7 coefficient 1/10 at three configurations")


E = sorted(sum(1 << i for i in c) for c in combinations(range(9), 4))


def candidates():
    first = [
        [(0, 1, 2, 3), (0, 1, 2, 4), (5, 6, 7, 8)],
        [(0, 1, 2, 3), (0, 1, 4, 5), (0, 6, 7, 8)],
        [(0, 1, 2, 3), (0, 1, 4, 5), (4, 6, 7, 8)],
        [(0, 1, 2, 3), (0, 4, 5, 6), (1, 4, 7, 8)],
    ]
    for row in first:
        yield sorted(sum(1 << i for i in c) for c in row for _ in range(2))
    rng = random.Random(32504)
    for j in range(7):
        while True:
            bag = [*range(9)] * 2 + [rng.randrange(9) for _ in range(6)]
            rng.shuffle(bag)
            edges = [bag[i : i + 4] for i in range(0, 24, 4)]
            if all(len(set(c)) == 4 for c in edges):
                yield sorted(sum(1 << i for i in c) for c in edges)
                break


def dets(p):
    return [det(tuple(p[i] for i in range(9) if e >> i & 1)) for e in E]


def ask(ps, rows):
    inp = (
        [len(ps)]
        + [x for p in ps for x in dets(p)]
        + [len(rows)]
        + reduce(operator.iadd, rows, [])
    )
    out = subprocess.check_output(
        [executable], input=" ".join(map(str, inp)), text=True
    )
    return [list(map(int, s.split())) for s in out.splitlines()]


def K(p):
    return Fraction(K0(p), 10)


def solve():
    possibilities = list(candidates())
    ps = [points(9, 10 + j) for j in range(14)]
    matrix = flint.fmpz_mat(ask(ps, possibilities)).transpose()
    R, _den, r = matrix.rref()
    cols = [next(j for j, z in enumerate(row) if z) for row in R.tolist()[:r]]
    rows = [possibilities[i] for i in cols]
    assert r == 10
    print("arity 9 basis rank", r, "columns", *cols, flush=True)
    result = None
    for seed in [33, 312]:
        p = points(10, seed)
        args = [x for i, j, x in merges(p)]
        allvalues = [dict(zip(args, col)) for col in ask(args, rows)]
        cols = [modulo(p, derivative(p, row.__getitem__)) for row in allvalues]
        rhs = modulo(p, bracket(p, 5, J, K))
        num = flint.fmpq_mat([list(map(str, col)) for col in cols + [rhs]]).transpose()
        reduced, r = num.rref()
        print(
            "rank", r, "sol", [str(row[-1]) for row in reduced.tolist()[:r]], flush=True
        )
        assert r == len(rows)
        assert all(
            int(reduced[i, j]) == int(i == j) and reduced[i, j] == int(i == j)
            for i in range(r)
            for j in range(r)
        )
        answer = [str(row[-1]) for row in reduced.tolist()[:r]]
        if result is not None:
            assert result == answer
        result = answer
    assert {"basis": rows, "coefficients": result} == DATA


def bs(ps):
    data = DATA
    unique = list(dict.fromkeys(ps))
    values = ask(unique, data["basis"])
    weights = list(map(Fraction, data["coefficients"]))
    return dict(zip(unique, (dot(weights, z) for z in zip(*values))))


def diagnose(p):
    ps = []
    for A in combinations(range(12), 4):
        a = subs(p, A)
        if not det(a):
            continue
        b = subs(p, opposite(12, A))
        ps.append(tuple(sorted((*b, plus(a)))))
    values = bs(ps)
    one = bracket(p, 5, J, lambda x: values.get(x, 0))
    two = bracket(p, 7, K, K)
    return one, two


def finish():
    for line in (HERE / "seven_plane.log").read_text().splitlines():
        w = json.loads(line)
        p = tuple(tuple(z[:4]) for z, u in w["waves"])
        a, b = diagnose(p)
        J_B = evaluate(w["waves"], a)
        K_K = evaluate(w["waves"], b) / 2
        print("seed", w["seed"], "JB", J_B, "KK/2", K_K, "R4", K_K - J_B, flush=True)
        assert (
            K_K - J_B
            == {149: Fraction(-296699052764, 175), 190: Fraction(-1007718111712, 175)}[
                w["seed"]
            ]
        )
        assert K_K == Fraction(w["half"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact assertions")
    with tempfile.TemporaryDirectory() as directory:
        executable = Path(directory) / "ninth"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-ftrapv",
                "-std=c++17",
                HERE / "ninth.cpp",
                "-o",
                executable,
            ],
            check=True,
        )
        dimensions()
        seventh()
        solve()
        finish()
