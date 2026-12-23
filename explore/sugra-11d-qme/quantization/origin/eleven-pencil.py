"""Order eleven. Normal chart tests and first jets in highest-vector coordinates."""

import sys
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from doubles import add, linear, rows_for, words
from resonances import check, dimensions, split_table, support, terms

PRIME = 1009


def accumulate(u, v, scale):
    for k, c in v.items():
        t = (u.get(k, 0) + scale * c) % PRIME
        if t:
            u[k] = t
        elif k in u:
            del u[k]


def eliminate(table, col, key=None):
    vec = {key: 1} if key is not None else None
    while col:
        x = max(col)
        y = col[x]
        if x not in table:
            b = pow(y, -1, PRIME)
            a = {}
            accumulate(a, col, b)
            w = {}
            if vec:
                accumulate(w, vec, b)
            table[x] = a, w
            return None
        a, w = table[x]
        accumulate(col, a, -y)
        if vec:
            accumulate(vec, w, -y)
    return vec


def highest(r, h, heads=None):
    modes, weights, _, _ = support(2, r)
    blocks = split_table(modes)
    groups = defaultdict(list)
    for grade, occ, indices in words(modes, weights, r, h, nonnegative=False):
        m = sum(occ)
        q = grade - m
        if q >= (0 if heads is None else -1):
            groups[m, q].append((occ, indices))

    index = {}
    basis = defaultdict(list)
    lowering, zero, one = {}, {}, {}
    for (m, q), sources in sorted(groups.items()):
        table = {}
        for occ, indices in sources:
            lower = linear(occ, indices, h, weights, modes, 1)
            deriv = terms(occ, indices, h, weights, blocks)
            upper = linear(occ, indices, h, weights, modes, -1)
            norm = pow(weights[indices[0]] * occ[indices[0]], -1, PRIME)
            for subset, (e, b) in zip(
                combinations(indices[1:], h - 1), upper, strict=True
            ):
                mask = (1 << indices[0]) + sum(1 << u for u in subset)
                key = occ, mask
                i = len(index)
                index[key] = i
                if q < 0:
                    a = next(deriv)
                    accumulate(a, b, 1)
                    zero[i] = {}
                    accumulate(
                        zero[i], {heads[k]: w for k, w in a.items() if k in heads}, norm
                    )
                    continue
                data = {}
                accumulate(data, e, norm)
                v = eliminate(table, data, i)
                if v:
                    basis[m, q].append((key, v))
                if heads is None:
                    continue
                f, d = next(lower)
                lowering[i] = {}
                accumulate(lowering[i], {index[k]: w for k, w in f.items() if w}, norm)
                a = next(deriv)
                accumulate(a, b, 1)
                zero[i], one[i] = {}, {}
                accumulate(
                    zero[i], {heads[k]: w for k, w in a.items() if k in heads}, norm
                )
                accumulate(
                    one[i], {heads[k]: w for k, w in d.items() if k in heads}, norm
                )
        if q >= 0:
            # The full rank of the raising action makes all chosen pivots rational units.
            assert len(table) == sum(
                comb(len(idx) - 1, h - 1) for _, idx in groups.get((m, q + 1), [])
            )
    assert sum(map(len, basis.values())) == sum(dimensions(2, r, h)[0][h].values())
    return basis, lowering, zero, one


def apply(matrix, vec):
    out = {}
    for k, c in vec.items():
        accumulate(out, matrix[k], c)
    return out


def repeated(r, h):
    top = highest(r, h + 1)[0]
    heads = {key: i for i, (key, _) in enumerate(t for w in top.values() for t in w)}
    hi, f, a, b = highest(r, h, heads)
    for (m, q), basis in hi.items():
        for _, v in basis:
            jac = apply(b, v)
            if q:
                z = apply(f, apply(f, v))
                accumulate(jac, apply(a, z), -pow(2 * (2 * q - 1), -1, PRIME))
            yield m + q, apply(a, v), jac


def distinct(r, h):
    modes, weights, _, balanced = support(3, r)
    blocks = split_table(modes)
    for occ in balanced:
        indices = [i for i, k in enumerate(occ) if k]
        if len(indices) < h:
            continue
        cols = terms(occ, indices, h, weights, blocks)
        lin = linear(occ, indices, h, weights, modes, 0)
        for vec, (_, b) in zip(cols, lin, strict=True):
            out, jac = {}, {}
            accumulate(out, vec, 1)
            accumulate(jac, b, 1)
            yield sum(occ), out, jac


def jet(n, r, h, expected):
    cols = list(repeated(r, h) if n == 2 else distinct(r, h))
    dims, toric, rank = dimensions(n, r, h + 1)
    assert (
        not toric[h + 1] and rank[h] == expected and len(cols) == sum(dims[h].values())
    )
    pivot = defaultdict(dict)
    for p in (1, 2):
        for grade, zero, one in cols:
            col = {(p, k): c for k, c in zero.items()}
            if p == 2:
                col.update({(1, k): c for k, c in one.items()})
            eliminate(pivot[grade - (2 if n == 2 else 1) * p], col)
        lower = sum(map(len, pivot.values()))
        print(
            "N R h",
            n,
            r,
            h,
            "generic",
            rank[h],
            "mod v^",
            p,
            "at least",
            lower,
            flush=True,
        )
        assert lower == p * expected - 1


def graded(n, r, h, grade):
    modes, weights, _, balanced = support(n, r)
    blocks = split_table(modes)
    if n == 2:
        src = words(modes, weights, r, 1)
    else:
        src = ((sum(o), o, [i for i, k in enumerate(o) if k]) for o in balanced)
    sizes = Counter()
    low = defaultdict(dict)
    for g, occ, idx in src:
        for j in range(h - 1, h + 4):
            if j > len(idx):
                continue
            dim = comb(len(idx) - 1, j - 1)
            if g - j == grade:
                sizes[j] += dim
            if n == 2 and g > sum(occ) and g - j == grade + 1:
                sizes[j] -= dim
        j = g - grade
        if j not in (h - 1, h + 2) or len(idx) < j:
            continue
        deriv = terms(occ, idx, j, weights, blocks)
        if n == 2:
            for col, (e, b) in zip(
                deriv, linear(occ, idx, j, weights, modes, -1), strict=True
            ):
                add(low[j], rows_for(e, b, col), PRIME)
        else:
            for col in deriv:
                add(low[j], col, PRIME)
    values = []
    for j in (h - 1, h + 2):
        rows = low[j]
        if n == 2:
            full = sum(k[0] for k in rows)
            assert full == sum(
                comb(len(idx) - 1, j - 1)
                for g, o, idx in words(modes, weights, r, j)
                if g > sum(o) and g - j == grade + 1
            )
        else:
            full = 0
        values.append(len(rows) - full)
    middle = (sizes[h], sizes[h + 1], sizes[h + 2])
    floor = middle[1] - middle[0] - middle[2] + sum(values)
    print(
        "N R h grade",
        n,
        r,
        h,
        grade,
        "sizes",
        *middle,
        "outer ranks",
        *values,
        "defect at least",
        floor,
    )
    assert floor == 1


def enumeration():
    frames = {sum(u) for d in range(5) for u in combinations((3, 5, 7, 9), d)}
    # At R=1,2,3 allow every planar degree up to the target, even unknown groups.
    planes = {r: range(7 + 2 * r) for r in (1, 2, 3)}
    planes.update({4: (12,), 5: (11,), 8: (9,)})
    rows = set()
    for r, degrees in planes.items():
        for n in range(2, r + 3):
            dims = dimensions(n, r, 9)[0]
            for h in range(1, 9):
                if not sum(dims[h + 1].values()):
                    continue
                if any(6 + 2 * r - h - j in frames for j in degrees):
                    rows.add((r, h))
    print("R h before one-vector exclusions", sorted(rows))
    assert rows == {
        (1, 1),
        (2, 1),
        (2, 2),
        (3, 1),
        (3, 2),
        (4, 2),
        (5, 2),
        (8, 1),
        (8, 3),
        (8, 4),
        (8, 5),
    }
    assert 2 * 3 + 5 * 2 - 1 + 3 * 3 == 24
    assert 2 * 8 + 5 * 2 - 1 == 25
    for r, h in sorted(rows):
        if h == 1:
            continue
        assert comb(h + 2, 2) > r
        for n in range(2, r + 3):
            if (r, h, n) in {(4, 2, 2), (4, 2, 3), (5, 2, 2), (8, 3, 2), (8, 3, 3)}:
                continue
            special, generic = check(n, r, h)
            assert special == generic


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    enumeration()
    assert check(2, 5, 3) == (13, 13)
    for N, R, H, grade, expected in (
        (2, 5, 2, 1, 70),
        (2, 8, 3, 1, 1393),
        (3, 8, 3, 0, 1301),
    ):
        graded(N, R, H, grade)
        jet(N, R, H, expected)
