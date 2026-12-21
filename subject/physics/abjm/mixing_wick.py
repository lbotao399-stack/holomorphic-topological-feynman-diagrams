"""Independent colour check through dimension six, with two indeterminate ranks."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import factorial, prod
from pathlib import Path

import sympy as sp
from sympy.polys.rings import ring

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mixing import character, contents, norm, partitions

R, N, M = ring("N1,N2", sp.ZZ)


def perm(parts):
    result = []
    for k in parts:
        j = len(result)
        result.extend(range(j + 1, j + k))
        result.append(j)
    return tuple(result)


def shape(p):
    todo = set(range(len(p)))
    lengths = []
    while todo:
        i = next(iter(todo))
        length = 0
        while i in todo:
            todo.remove(i)
            length += 1
            i = p[i]
        lengths.append(length)
    return tuple(sorted(lengths, reverse=True))


def multiply(p, q):
    return tuple(p[j] for j in q)


def transpose(p, i, j):
    x = list(p)
    x[i], x[j] = x[j], x[i]
    return tuple(x)


@cache
def free(n):
    # sigma and tau pair Y^1 and bar Y_2 with their conjugates.
    # The cycle counts are those of mu^-1 a b and b, where
    # a = sigma^-1 nu^-1 sigma and b = sigma^-1 tau.
    perms = list(permutations(range(n)))
    types = {p: shape(p) for p in perms}
    sizes = Counter(types.values())
    counts = {p: len(types[p]) for p in perms}
    traces = {}
    for p in perms:
        bins = Counter((counts[multiply(p, b)], counts[b]) for b in perms)
        traces[p] = R.from_dict(dict(bins))
    result = {}
    for mu in partitions(n):
        p = perm(mu)
        inverse = tuple(p.index(i) for i in range(n))
        for nu in partitions(n):
            val = sum(
                (traces[multiply(inverse, a)] for a in perms if types[a] == nu), R.zero
            )
            val *= factorial(n) // sizes[nu]
            assert sum(val.values()) == factorial(n) ** 2
            result[mu, nu] = val
    return result


def remove_pair(mu):
    # A_i carries u_i,h_i and B_j carries h_j,u_mu(j).
    # Identify their open indices, then follow the remaining scalar lines.
    q = perm(mu)
    n = len(q)
    ans = Counter()
    for i in range(n):
        for j in range(n):
            u = tuple(q[j] if k == i else k for k in range(n))
            h = tuple(j if k == i else k for k in range(n))
            first = {u[k]: h[k] for k in range(n) if k != i}
            second = {h[k]: u[q[k]] for k in range(n) if k != j}
            assert len(first) == len(second) == n - 1
            keys = sorted(first)
            p = tuple(keys.index(second[first[k]]) for k in keys)
            ans[shape(p), int(i == q[j]), int(i == j)] += 1
    assert sum(ans.values()) == n * n
    return {
        label: sum(
            (
                count * N**a * M**b
                for (part, a, b), count in ans.items()
                if part == label
            ),
            R.zero,
        )
        for label in partitions(n - 1)
    }


def wick(n):
    tree = free(n)
    lower = free(n - 1)
    cap = {mu: remove_pair(mu) for mu in partitions(n)}
    result = {}
    for mu in partitions(n):
        moves = Counter(
            shape(transpose(perm(mu), i, j)) for i, j in combinations(range(n), 2)
        )
        for nu in partitions(n):
            swap = sum((c * tree[p, nu] for p, c in moves.items()), R.zero)
            pair = sum(
                (
                    x * lower[p, q] * y
                    for p, x in cap[mu].items()
                    if x
                    for q, y in cap[nu].items()
                    if y
                ),
                R.zero,
            )
            result[mu, nu] = (tree[mu, nu], swap, pair)
    return result


def schur(n):
    shapes = partitions(n)
    norms = {p: norm(p, N + M, N * M) for p in shapes}
    above = {
        t: [p for p in shapes if all(x <= y for x, y in zip(t, p)) and len(t) <= len(p)]
        for t in partitions(n - 1)
    }
    # F_R / F_T is a single box polynomial. Never invert a vanishing norm.
    lower = {}
    for t, rows in above.items():
        for p in rows:
            extra = list((Counter(contents(p)) - Counter(contents(t))).elements())
            assert len(extra) == 1
            lower[p, t] = (N + extra[0]) * (M + extra[0])
    chars = {(p, mu): character(p, mu) for p in shapes for mu in shapes}
    removed = {
        (t, mu): sum((chars[p, mu] * lower[p, t] for p in rows), R.zero)
        for t, rows in above.items()
        for mu in shapes
    }
    out = {}
    for mu in shapes:
        for nu in shapes:
            diag = [chars[p, mu] * chars[p, nu] * norms[p] for p in shapes]
            out[mu, nu] = (
                sum(diag, R.zero),
                sum((x * sum(contents(p)) for p, x in zip(shapes, diag)), R.zero),
                sum(
                    (
                        removed[t, mu] * removed[t, nu] * norm(t, N + M, N * M)
                        for t in above
                    ),
                    R.zero,
                ),
            )
    return out


def three_dimensions(n, entry):
    tree, swap, pair = entry
    # Coefficient multiplying zeta(2), source (6.11).
    return -n * ((N + M) ** 2 - 2) * tree - 2 * (N + M) * swap + 2 * pair


def checks():
    for n in range(1, 7):
        direct = wick(n)
        expected = schur(n)
        assert direct == expected
        for (mu, nu), entry in direct.items():
            assert entry == direct[nu, mu]
            value = three_dimensions(n, entry)
            assert value == value.compose([(N, M), (M, N)])
            assert value.evaluate([(N, 1), (M, 1)]) == 0
            z = prod(i**k * factorial(k) for i, k in Counter(mu).items())
            assert entry[0].get((n, n), 0) == (z if mu == nu else 0)
            assert entry[2].get((n + 1, n + 1), 0) == (
                z * mu.count(1) if mu == nu else 0
            )
            assert value.get((n + 1, n + 1), 0) == (
                -2 * (n - mu.count(1)) * z if mu == nu else 0
            )
        print(
            "n",
            n,
            "| matrix entries",
            len(direct),
            "| free Wick pairs per entry",
            factorial(n) ** 2,
            "| tree, swap, pair identical",
        )
    for key in [((3, 2, 1), (2, 2, 2)), ((6,), (6,)), ((1,) * 6, (1,) * 6)]:
        entry = direct[key]
        point = [(N, 3), (M, 5)]
        print(
            key,
            "| ranks 3,5 | tree, swap, pair",
            tuple(x.evaluate(point) for x in entry),
            "| coefficient of zeta(2)",
            three_dimensions(6, entry).evaluate(point),
        )


if __name__ == "__main__":
    checks()
