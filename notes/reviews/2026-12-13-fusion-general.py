"""Generic conserved fusion complex, independent rank test at four arities.

Evaluate every target array on motions supported on two labels. Pack an F3
row by the sets of its positive and negative entries as Python integers.
The only imported linear algebra is for small constraint matrices.
"""

from itertools import combinations
from functools import cache
from random import Random
from math import comb
from flint import nmod_mat
import json, sys


def add(a, b, c, d):
    return ((a ^ c) & ~(b | d)) | (b & d), ((b ^ d) & ~(a | c)) | (a & c)


class Basis:
    def __init__(self):
        self.rows = {}

    def insert(self, a, b):
        while a or b:
            i = (a | b).bit_length()
            if a.bit_length() != i:
                a, b = b, a
            r = self.rows.get(i)
            if r is None:
                self.rows[i] = (a, b)
                return True
            # Add (d,c), the negative of (c,d), to (a,b).
            c, d = r
            a, b = add(a, b, d, c)
        return False


def dot(x, y):
    return sum(a * b for a, b in zip(x, y)) % 3


def kernel(p):
    A, d = nmod_mat(p, 3).nullspace()
    return tuple(tuple(int(A[i, j]) for i in range(len(p[0]))) for j in range(d))


def fixture(n):
    rng = Random(700 + n)
    for trial in range(500):
        waves = [tuple(rng.randrange(3) for _ in range(5)) for i in range(n - 1)]
        waves.append(tuple(-sum(a) % 3 for a in zip(*waves)))
        lines = {tuple(c * t % 3 for t in row) for row in waves for c in (1, 2)}
        if len(lines) != 2 * n:
            continue
        # On z_i=0 the other coordinates are functions on the space
        # of dependencies among the other n-1 momenta. Test their squares.
        for i in range(n):
            ker = kernel(list(zip(*(waves[:i] + waves[i + 1 :]))))
            if len(ker) != n - 6:
                break
            coeff = [
                [a * b % 3 for a, b in zip(x, y)]
                for j, x in enumerate(ker)
                for y in ker[: j + 1]
            ]
            if nmod_mat(coeff, 3).rank() != n - 1:
                break
        else:
            return waves, trial
    raise ValueError(n)


def plus(a, b):
    return tuple((x + y) % 3 for x, y in zip(a, b))


@cache
def doubled(a, b):
    return kernel([a, b])


def motions(p):
    # The motion supported on i,j by v,-v has no ij pairing.
    # Against edges ik and jk the values are p_k(v) and -p_k(v).
    n = len(p)
    assert nmod_mat(list(p), 3).rank() == 5 and all(any(t) for t in p)
    local = list(combinations(range(n), 2))
    idx = {e: k for k, e in enumerate(local)}
    span = Basis()
    data = []
    for i, j in local:
        for v in doubled(p[i], p[j]):
            assert dot(v, p[i]) == dot(v, p[j]) == 0
            row = [0] * len(local)
            for k, t in enumerate(p):
                if k not in (i, j):
                    z = dot(v, t)
                    row[idx[min(k, i), max(k, i)]] = z
                    row[idx[min(k, j), max(k, j)]] = (-z) % 3
            a = sum(1 << k for k, t in enumerate(row) if t == 1)
            b = sum(1 << k for k, t in enumerate(row) if t == 2)
            if span.insert(a, b):
                data.append(row)
            if len(data) == 4 * n - 15:
                return data
    raise ValueError(n, len(data))


def wedge(a, b):
    x = y = 0
    for i in range(len(a) - 1, 0, -1):
        for j in range(i - 1, -1, -1):
            z = (a[j] * b[i] - a[i] * b[j]) % 3
            x = 2 * x + (z == 1)
            y = 2 * y + (z == 2)
    return x, y


def verify(n):
    p, trial = fixture(n)
    first = list(combinations(range(n), 2))
    global_forms = dict(zip(first, zip(*motions(p))))
    partition = {}
    composition = {}
    div = Basis()
    trace = Basis()
    # Use complete partition keys as sorted blocks represented by bit masks.
    for i, j in first:
        e = (i, j)
        q = [p[k] for k in range(n) if k not in e] + [plus(p[i], p[j])]
        parts = [(k,) for k in range(n) if k not in e] + [e]
        local = motions(q)
        ids = []
        for a, b in combinations(range(len(parts)), 2):
            key = tuple(
                sorted(
                    sum(1 << k for k in block)
                    for block in [s for h, s in enumerate(parts) if h not in (a, b)]
                    + [parts[a] + parts[b]]
                )
            )
            ids.append(partition.setdefault(key, len(partition)))
            terms = [
                global_forms[tuple(sorted((u, v)))] for u in parts[a] for v in parts[b]
            ]
            form = [sum(t) % 3 for t in zip(*terms)]
            column = wedge(global_forms[e], form)
            div.insert(*column)
            composition[key] = add(*composition.get(key, (0, 0)), *column)
        for row in local:
            trace.insert(
                sum(1 << k for k, t in zip(ids, row) if t == 1),
                sum(1 << k for k, t in zip(ids, row) if t == 2),
            )
    assert set(composition.values()) == {(0, 0)}
    assert len(partition) == comb(n, 3) + 3 * comb(n, 4)
    target = comb(n, 2) * (4 * n - 19)
    jrank = len(div.rows)
    drank = len(trace.rows)
    assert jrank == comb(4 * n - 15, 2) - 10, (jrank, n)
    assert drank == target - jrank, (drank, target, jrank, n)
    return dict(
        waves=n,
        fixture_trial=trial,
        trace_columns=len(partition),
        dimension=target,
        trace_rank=drank,
        exterior_rank=jrank,
        ambiguity=len(partition) - drank,
    )


if __name__ == "__main__":
    assert all(
        add(int(a == 1), int(a == 2), int(b == 1), int(b == 2))
        == (((a + b) % 3 == 1), ((a + b) % 3 == 2))
        for a in range(3)
        for b in range(3)
    )
    sizes = tuple(map(int, sys.argv[1:])) or (10, 12, 14, 17)
    print(json.dumps([verify(n) for n in sizes], indent=2))
