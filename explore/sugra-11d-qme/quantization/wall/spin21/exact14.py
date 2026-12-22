"""Verify the characteristic-zero annihilators used by fourteen.hpp."""

import itertools
import os
import sys
from collections import defaultdict
from math import comb, factorial, prod
from pathlib import Path
from random import Random

from flint import fmpq, fmpz_mat

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path.insert(0, str(wall / "cartan18"))
from table import P, digit, labels, parts


def residue(x):
    return int(x.numerator) * pow(int(x.denominator), -1, P) % P


roots = []
for i, j in itertools.combinations(range(8), 2):
    for x, y in itertools.product([-2, 2], repeat=2):
        v = [0] * 8
        v[i] = x
        v[j] = y
        roots.append(v)
roots.extend(r for r in itertools.product([-1, 1], repeat=8) if prod(r) == 1)
assert __debug__ and len(roots) == 240


def calc(t, u):
    x, y = u[:8], u[8:16]
    a = [sum(i * j for i, j in zip(x, r)) for r in roots]
    if t == 14:
        return sum(v**14 for v in a)
    b = [sum(i * j for i, j in zip(y, r)) for r in roots]
    v = []
    for j in range(5):
        weights = [r ** (7 - j) * s**j for r, s in zip(a, b)]
        v.append([sum(r[i] * w for r, w in zip(roots, weights)) for i in range(8)])
    return fmpq(
        sum(
            (-1) ** j * comb(4, j) * sum(i * k for i, k in zip(v[j], v[4 - j]))
            for j in range(5)
        ),
        4,
    )


d = defaultdict(fmpq)
lines = []
for w in [(14, 0, 0), (10, 4, 0)]:
    bs = parts(w)
    g = Random(201826)
    vals = []
    M = []
    for _ in bs:
        x = [g.randrange(P) for i in range(24)]
        a = calc(w[0], x)
        x[7] *= -1
        x[15] *= -1
        b = calc(w[0], x)
        val = fmpq(a + b) / 2
        assert val.denominator == 1
        vals.append([int(val.numerator)])
        traces = {
            z: 2 * sum(i ** z[0] * j ** z[1] for i, j in zip(x[:8], x[8:16]))
            for B in bs
            for z in B
        }
        M.append([prod(traces[z] for z in B) for B in bs])
    ans = fmpz_mat(M).solve(fmpz_mat(vals))
    for B, v in zip(bs, ans.entries()):
        if min(map(sum, B)) < 4:
            continue
        c = residue(v)
        if c:
            lines.append(
                " ".join((labels(w), digit(map(sum, B)), *map(digit, B), str(c)))
            )
        for perm in itertools.permutations(B):
            r = tuple(map(sum, perm))
            y = tuple(h[1] for h in perm)
            d[r, y] += v * prod(factorial(i - j) * factorial(j) for i, j in zip(r, y))
assert lines == (wall / "cartan18" / "fourteen.txt").read_text().splitlines()

pairs = [(10, 4), (4, 10), (8, 6), (6, 8), (6, 4, 4), (4, 6, 4), (4, 4, 6)]
single = [(14,)] + pairs[:-1]


def annihilator(col):
    digits, _ = col.split("/")
    _, u, v, t, h, index = map(int, digits)
    pivots = {}
    for i, r in enumerate((pairs if v else single)[: index + 1]):
        scale = prod(2 * m for m in r[2 if v else 1 :])
        x = [d[r, (0,) * len(r)]] + [
            d[r, (j, 4 - j) + (0,) * (len(r) - 2)]
            if j <= u + t and 4 - j <= v + h and len(r) >= 2
            else fmpq(0)
            for j in range(5)
        ]
        x = [z * scale for z in x]
        for j in range(len(x)):
            c = x[j]
            if not c:
                continue
            if j in pivots:
                x = [z - c * b for z, b in zip(x, pivots[j])]
            else:
                assert residue(c)
                pivots[j] = [z / c for z in x]
                break
        if i == index:
            assert not any(x), col
    assert i == index


types = count = 0
for line in (here / "columns.txt").read_text().splitlines():
    data = line.split()
    n = int(data[16])
    if n:
        types += 1
        for col in data[-n:]:
            annihilator(col)
            count += 1
print(
    "Rational Cartan coefficients",
    len(lines),
    "supplementary annihilators",
    count,
    "on",
    types,
    "types",
)
