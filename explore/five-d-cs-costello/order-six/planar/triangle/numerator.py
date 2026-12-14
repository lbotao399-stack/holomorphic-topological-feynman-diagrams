"""Triangle orientations and compressed numerator input for h=4."""

from tri import diags, orientation, sign, tri
from flint import fmpz_mat
from itertools import product, combinations
from tempfile import TemporaryDirectory
from pathlib import Path
from math import prod, factorial
import subprocess, itertools
from fractions import Fraction as F
from collections import Counter, defaultdict
import json

POINT = ((0, 0), (1, 0), (0, 1))


def unit(i):
    return tuple(int(j + 3 == i) for j in range(4))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def kr(c, p):
    return tuple(k * x for k in p for x in c)


def data(T):
    G = defaultdict(list)
    for i, j in diags(T):
        G[(0 if i < 3 else i, j)].append(i)
    E = tuple(sorted(G))
    for removed in E:
        reached = {0}
        for _ in range(len(T)):
            for i, j in E:
                if (i, j) != removed and (i in reached or j in reached):
                    reached.update((i, j))
        assert len(reached) == 1 + (len(T) - 1) // 2
    return E, tuple(G[e] for e in E)


def inputs(T, p):
    E, G = data(T)
    m = len(G)
    b = 12 - m
    C = [minus(unit(j), unit(i)) for i, j in E]
    B = [(g, l) for g, a in enumerate(G) for l in range(1, len(a))]

    def fac(h, l):
        return [int(l == 0)] + [int(h == g) * (int(k == l) - int(l == 0)) for g, k in B]

    def offset(h, k):
        return [
            sum(int(i == k + 1) * x for i, x in zip(G[h], z))
            for z in zip(*(fac(h, l) for l in range(len(G[h]))))
        ]

    def integ(u):
        ans = F(1)
        for h, v in enumerate(G):
            S = list(B.index((h, l)) + 1 for l in range(1, len(v)))
            q = [u.count(k) for k in S]
            ans *= F(prod(map(factorial, q)), factorial(sum(q) + len(v) - 1))
        return ans

    def moment(u):
        return sum(x * integ(u + (i,)) for i, x in enumerate(offset(p, 0)) if x)

    tail = [kr(C[g], minus(POINT[G[g][l]], POINT[G[g][0]])) for g, l in B]
    D = kr(C[p], POINT[1])
    A = [g for g in range(m) if g != p]
    J = [((0 if i < 3 else i, j), i) for i, j in diags(T)]
    order = sign([J.index((E[g], v)) for g in range(m) for v in G[g]])
    # Columns (R_0...R_(m-1),shares) to interleaved columns.
    order *= (-1) ** (p + sum((m - 1 - g) for g, _ in B))
    a = [m, p, orientation(T) * order]
    a.extend(x for col in C for x in col)
    a.extend(x for h in range(m) for j in range(2) for x in offset(h, j))
    for q in itertools.product(range(1 + b), repeat=4):
        y = moment(q) * factorial(10)
        assert y.denominator == 1
        a.append(y.numerator)
    pieces = []
    for u in combinations(A, 4):
        z = int(fmpz_mat([C[x] for x in u]).det())
        if not z:
            continue
        v = tuple(j for j in A if j not in u)
        z *= sign(u + v)
        for mask in product(range(2), repeat=len(v)):
            y = int(fmpz_mat([D] + [kr(C[j], POINT[k + 1]) for j, k in zip(v, mask)] + tail).det())
            if not y:
                continue
            ids = [j * 2 + k for j, k in zip(v, mask)]
            pieces.append((*u, z * y, *(ids + [-1] * (4 - len(v)))))
    a.append(len(pieces))
    for u in pieces:
        a.extend(u)
    return a if pieces else []


def pivoted():
    for k, T in enumerate(tri(4)):
        E, G = data(T)
        for p, s in enumerate(G):
            if 1 in s and 0 not in s:
                a = inputs(T, p)
                if a:
                    yield k, p, T, E, G, a


HERE = Path(__file__).resolve().parent


def run():
    graphs = list(pivoted())
    data = "".join(" ".join(map(str, t[-1])) + "\n" for t in graphs)
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "numerator"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=all",
                str(HERE / "numerator.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        lines = subprocess.run(
            [str(exe)], input=data, check=True, text=True, capture_output=True
        ).stdout.splitlines()
    P = defaultdict(Counter)
    stats = Counter()
    for (k, p, T, E, G, a), line in zip(graphs, lines, strict=True):
        q = list(map(int, line.split()))
        for m, v in zip(q[::2], q[1::2], strict=True):
            if m < 0:
                break
            h = [0] * len(G)
            for i in range(len(G)):
                if i != p:
                    h[i], m = m % 3, m // 3
            h[p] = 10 - sum(h)
            stats[h[p]] += 1
            assert 0 <= h[p] <= 3, (k, p, T, E, G, h)
            powers = tuple(len(g) + x for x, g in zip(h, G))
            assert sum(powers) == 22
            P[E][powers] += v
    out = ""
    for E, t in P.items():
        out += (
            json.dumps([E, [[p, str(F(v, 4 * factorial(10)))] for p, v in t.items() if v]]) + "\n"
        )
    assert out == (HERE / "polys.jsonl").read_text()
    return dict(
        pivots=len(graphs),
        tagged_terms=sum(stats.values()),
        degrees=dict(sorted(stats.items())),
        raw_powers=sum(map(len, P.values())),
        nonzero_powers=sum(v != 0 for t in P.values() for v in t.values()),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
