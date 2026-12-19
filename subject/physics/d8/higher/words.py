"""Determinant contractions and the positive-jet differential."""

from collections import Counter
from itertools import chain
from random import Random
import subprocess

from dimensions import types


def orders(n, k):
    for t in types(4 * k):
        if len(t) == n and max(t) <= k:
            yield t


def generate(n, k, count, seed=71378):
    rng = Random(seed)
    profiles = list(orders(n, k))
    shapes = list(types(n, 2))
    for _ in range(count):
        d = list(rng.choice(profiles))
        sizes = rng.choice(shapes)
        rng.shuffle(d)
        while True:
            digit = [sum(1 << j for j in rng.sample(range(k), r)) for r in d]
            if all(sum(bool(a & 1 << i) for a in digit) == 4 for i in range(k)):
                break
        yield sizes, tuple(digit)


def diff(word):
    sizes, w = word
    for i, m in enumerate(w):
        j, c = 0, 0
        while c + sizes[j] <= i:
            c += sizes[j]
            j += 1
        new = sizes[:j] + (sizes[j] + 1,) + sizes[j + 1 :]
        x = (m - 1) & m
        while x:
            yield (-1) ** (i + 1), (new, w[:i] + (x, m - x) + w[i + 1 :])
            x = (x - 1) & m


def check(words):
    for w in words:
        two = Counter()
        for x, u in diff(w):
            for y, t in diff(u):
                two[t] += x * y
        assert not any(two.values())


def samples(n, count, seed=42187, diagonals=0, span=5):
    rng = Random(seed)
    for _ in range(count):
        m = n - diagonals
        seq = [0, 1, 2] * (m // 3) + list(range(m % 3))
        while True:
            rng.shuffle(seq)
            if all(seq[i] != seq[i - 1] for i in range(m)):
                break
        edges = [(seq[i - 1], seq[i]) for i in range(m)]
        for i in range(diagonals):
            a = rng.randrange(3)
            edges.append((a, a))
        rng.shuffle(edges)
        mom = [[rng.randrange(-span, span + 1) for _ in range(4)] for _ in range(n - 1)]
        mom.append([-sum(x) for x in zip(*mom, strict=True)])
        yield tuple((*e, *p) for e, p in zip(edges, mom, strict=True))


def line(t):
    return " ".join(map(str, t))


def matrix(binary, k, words, pts, derive=True, charge=-1, exact=False, *, sl2=False):
    n = len(pts[0])
    terms = []
    for index, w in enumerate(words):
        assert sum(w[0]) == len(w[1]) == n - int(derive)
        for scale, (sizes, digits) in diff(w) if derive else [(1, w)]:
            table = [
                [i for i, x in enumerate(digits) if x & (1 << j)] for j in range(k)
            ]
            assert all(len(x) == 4 for x in table)
            terms.append(line([index, scale, len(sizes), *sizes, *chain(*table)]))
    data = (
        "\n".join(
            [
                line([n, k, charge, len(words), len(pts), len(terms)]),
                *terms,
                *(line(chain(*p)) for p in pts),
            ]
        )
        + "\n"
    )
    assert not (exact and sl2)
    flags = ["--exact"] if exact else ["--sl2"] if sl2 else []
    out = subprocess.check_output([binary, *flags], input=data, text=True)
    return [list(map(int, t.split())) for t in out.splitlines()]


def pivots(matrix):
    rows = []
    base = {}
    p = 1009
    for i, r in enumerate(matrix):
        row = r.copy()
        for j in range(len(row)):
            a = row[j] % p
            if not a:
                continue
            if j not in base:
                x = pow(a, -1, p)
                base[j] = [(b * x) % p for b in row]
                rows.append(i)
                break
            for h in range(j + 1, len(row)):
                row[h] -= a * base[j][h]
    return rows, list(base)
