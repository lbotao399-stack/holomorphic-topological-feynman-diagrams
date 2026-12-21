"""Independent expansion of the odd labels and raw brackets in the octic probes."""

import ctypes
import json
import subprocess
import sys
from collections import Counter
from functools import cache
from itertools import chain, combinations, permutations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from sympy import Matrix


def sign(a):
    return (-1) ** sum(x > y for x, y in combinations(a, 2))


def terms(spec, labels, v):
    i, j, l, k, t = map(int, spec)
    odd = k - 2 * t
    assert odd == len(labels) and set(labels) <= {1, 2, 3}
    pair = j - l - v
    triple = l - k + t + v
    assert min(v, odd - v, pair, triple) >= 0
    blocks = [tuple(permutations([1, 2]))] * pair + [
        tuple(permutations([1, 2, 3]))
    ] * triple
    for pairs in product(*blocks):
        suffix = tuple(chain(*pairs))
        s = 1
        for a in pairs:
            s *= sign(a)
        for assignment in permutations(range(odd)):
            us = tuple(labels[x] for x in assignment)
            if us[:v] != (3,) * v:
                continue
            word = (
                (9,) * t
                + (1,) * (i - j)
                + tuple(4 + x for x in assignment)
                + us[v:]
                + suffix
            )
            assert len(word) == i + j + l - k
            yield word, s * sign(assignment)


@cache
def expand(word):
    if len(word) == 1:
        return {word: 1}
    out = Counter()
    for r, d in expand(word[1:]).items():
        out[word[:1] + r] += d
        out[r + word[:1]] -= d
    return {u: c for u, c in out.items() if c}


def twist(seq):
    return min(seq[i:] + seq[:i] for i in range(len(seq)))


@cache
def canon(word, metric):
    if metric:
        terms = Counter()
        for seq, d in expand(word[1:]).items():
            terms[twist(word[:1] + seq)] += d
    else:
        terms = expand(word)
    a = sorted((u, d) for u, d in terms.items() if d)
    if not a:
        return (), 0
    s = 1 if a[0][1] > 0 else -1
    return tuple((u, c * s) for u, c in a), s


def raw(spec, labels, desc):
    v, layout, perm = desc
    assert (
        len(layout) >= 8
        and len(layout) <= 10
        and sum(layout) == len(perm)
        and sorted(perm) == list(range(len(perm)))
    )
    assert all(d >= 2 for d in layout[8:]) and all(1 <= d <= 8 for d in layout)
    terms0 = Counter()
    for a, s in terms(spec, labels, v):
        seq = iter(a[i] for i in perm)
        pieces = []
        for ix, d in enumerate(layout):
            code, sgn = canon(tuple(next(seq) for _ in range(d)), ix >= 8)
            s *= sgn
            if not s:
                break
            pieces.append(code)
        if not s:
            continue
        terms0[tuple(sorted(pieces[:8]) + sorted(pieces[8:]))] += s
    return [(a, s) for a, s in terms0.items() if s]


def test(keys=None):
    data = json.loads((Path(__file__).resolve().parents[1] / "octic.json").read_text())
    for k in sorted(data):
        if keys and k not in keys:
            continue
        labels, cols = data[k]
        rows = [raw(k, labels, col) for col in cols]
        yield k, rows


P = 10007


def minor(k, rows, fn):
    size = len(rows)
    x = np.random.default_rng(128 + int(k)).integers(P, size=(10, size, 8, 8))

    @cache
    def word(a):
        if len(a) == 1:
            return x[a[0]]
        return (word(a[:-1]) @ x[a[-1]]) % P

    @cache
    def poly(a):
        return sum(word(r) * d for r, d in a) % P

    alphabet = sorted({q for row in rows for a, _ in row for q in a[:8]})
    mats = np.array([poly(a) for a in alphabet], dtype=np.int32, order="C")
    label = {a: i for i, a in enumerate(alphabet)}
    subsets = {}

    @cache
    def expr(seq):
        t = Counter({(): 1})
        for a in seq:
            t.update({z + (label[a],): -d for z, d in t.items()})
        return [(subsets.setdefault(z, len(subsets)), c) for z, c in t.items() if z]

    out = []
    for row in rows:
        data = []
        for a, d in row:
            y = np.full(size, d, dtype=np.int64)
            for term in a[8:]:
                y = y * np.trace(poly(term), axis1=1, axis2=2) % P
            data.append((expr(a[:8]), y))
        out.append(data)
    positions = np.full((len(subsets), 8), -1, dtype=np.int32)
    for z, i in subsets.items():
        positions[i, : len(z)] = z
    values = np.empty((len(subsets), size), dtype=np.int32)
    fn(len(subsets), size, mats.ctypes.data, positions.ctypes.data, values.ctypes.data)

    @cache
    def mixed(seq):
        inds, c = zip(*seq)
        return np.array(c, dtype=np.int64) @ values[list(inds)] % P

    mat = [(sum(mixed(tuple(e)) * y for e, y in row) % P).tolist() for row in out]
    d = int(Matrix(mat).det(method="domain-ge")) % P
    print(k, size, d, "subsets", len(subsets), flush=True)
    assert d
    word.cache_clear()
    poly.cache_clear()
    expr.cache_clear()
    mixed.cache_clear()
    return size


if __name__ == "__main__":
    with TemporaryDirectory() as base:
        path = Path(base) / "sets.dylib"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-shared",
                "-fPIC",
                Path(__file__).resolve().with_name("sets.cpp"),
                "-o",
                path,
            ],
            check=True,
        )
        fn = ctypes.CDLL(str(path)).subsets
        fn.argtypes = [ctypes.c_int] * 2 + [ctypes.c_void_p] * 3
        fn.restype = None
        print("total", sum(minor(k, rows, fn) for k, rows in test(sys.argv[1:])))
