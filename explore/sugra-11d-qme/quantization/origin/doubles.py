"""The repeated-eigenvalue and first distinct normal rank tests."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from resonances import check, dimensions, sgn, split_table, support, terms


def words(modes, weights, r, h, nonnegative=True):
    # Positive charge on cochains is (j-i)/2.
    occ = [0] * len(modes)

    def walk(start, left, q, length, last):
        if not left:
            if not nonnegative or q >= 0:
                indices = [i for i in range(last + 1) if occ[i]]
                if len(indices) >= h:
                    yield q + length, tuple(occ[: last + 1]), indices
            return
        for k in range(start, len(modes)):
            w = weights[k]
            if w > left:
                break
            i, j = modes[k]
            occ[k] += 1
            yield from walk(k, left - w, q + (j - i) // 2, length + 1, k)
            occ[k] -= 1

    yield from walk(0, 2 * r, 0, 0, -1)


def linear(occ, indices, h, weights, modes, step):
    # On two normal variables use E=P d_Q, F=Q d_P.
    # Step zero is the diagonal generator P d_P - Q d_Q.
    for subset in combinations(indices[1:], h - 1):
        base = sum(1 << i for i in subset)
        e = Counter()
        delta = Counter()
        for u in indices:
            if base >> u & 1:
                continue
            factor = weights[u] * occ[u] * sgn(base, u)
            mask = base | (1 << u)
            for k in indices:
                i, j = modes[k]
                if i + step < 0 or j - step < 0:
                    continue
                newindex = k + step
                assert modes[newindex] == (i + step, j - step)
                coeff = {-1: j + 1, 1: i + 1, 0: i - j}[step]
                c = factor * coeff
                occ2 = list(occ)
                if newindex == len(occ2):
                    occ2.append(0)
                occ2[k] -= 1
                occ2[newindex] += 1
                while occ2[-1] == 0:
                    occ2.pop()
                occ2 = tuple(occ2)
                lower = 1 << next(v for v, m in enumerate(occ2) if m)
                occupied = mask >> k & 1
                if occupied and not (mask >> newindex & 1):
                    new = mask ^ (1 << k) ^ (1 << newindex)
                    if new & lower:
                        e[occ2, new] += c
                if occ[k] > occupied:
                    mult = c * (occ[k] - occupied)
                    if mask & lower:
                        e[occ2, mask] += mult
                    if not mask >> newindex & 1 and (mask | (1 << newindex)) & lower:
                        delta[occ2, mask | (1 << newindex)] += mult * sgn(
                            mask, newindex
                        )
        yield e, delta


def add(rows, col, prime=None):
    while col:
        pivot = max(col)
        value = col.pop(pivot)
        if prime:
            value %= prime
        if not value:
            continue
        if pivot not in rows:
            if prime:
                inv = pow(value, -1, prime)
                rows[pivot] = {
                    key: v * inv % prime for key, v in col.items() if v % prime
                }
            else:
                rows[pivot] = {key: Fraction(v, value) for key, v in col.items() if v}
            return
        for key, v in rows[pivot].items():
            col[key] -= value * v


def rows_for(e, b, vec):
    col = Counter({(1, *k): v for k, v in e.items()})
    col.update({(0, *k): v for k, v in vec.items()})
    col.update({(0, *k): v for k, v in b.items()})
    return col


def nilpotent(r, h, prime=1009):
    modes, weights, _, _ = support(2, r)
    blocks = split_table(modes)
    dims, _, ranks = dimensions(2, r, h + 1)
    by_grade = defaultdict(list)
    for grade, occ, indices in words(modes, weights, r, h):
        by_grade[grade].append((occ, indices))
    low = full = 0
    for grade, sources in sorted(by_grade.items()):
        stacked = {}
        count = 0
        for occ, indices in sources:
            cols = terms(occ, indices, h, weights, blocks)
            aug = linear(occ, indices, h, weights, modes, -1)
            for vec, (e, b) in zip(cols, aug, strict=True):
                count += 1
                add(stacked, rows_for(e, b, vec), prime)
        erank = sum(k[0] for k in stacked)
        need = count - erank
        low += need
        full += len(stacked) - erank
        print(
            "grade",
            grade,
            "columns",
            count,
            "highest",
            need,
            "nilpotent rank",
            len(stacked) - erank,
        )
    assert low == sum(dims[h].values())
    print("R h", r, h, "generic", ranks[h], "nilpotent", full, "prime", prime)
    assert full == ranks[h]


def first_orders(n):
    r, h = 4, 2
    modes, weights, _, balanced = support(n, r)
    dims, _, ranks = dimensions(n, r, h + 1)
    blocks = split_table(modes)
    if n == 2:
        all_words = words(modes, weights, r, h, nonnegative=False)
    else:
        all_words = ((0, occ, [i for i, k in enumerate(occ) if k]) for occ in balanced)
    special = {}
    first = {}
    columns = 0
    for _, occ, indices in all_words:
        if len(indices) < h:
            continue
        cols = terms(occ, indices, h, weights, blocks)
        aug = linear(occ, indices, h, weights, modes, 1 if n == 2 else 0)
        ext = linear(occ, indices, h, weights, modes, -1) if n == 2 else None
        for vec, (lower, dlower) in zip(cols, aug, strict=True):
            columns += 1
            if n == 2:
                raise_op, draise = next(ext)
            else:
                lower, raise_op, draise = {}, {}, {}
            zero = rows_for(raise_op, draise, vec)
            one = rows_for(lower, dlower, {})
            add(special, zero.copy())
            add(first, Counter({(0, *k): v for k, v in zero.items()}))
            jet = Counter({(1, *k): v for k, v in zero.items()})
            jet.update({(0, *k): v for k, v in one.items()})
            add(first, jet)
    torus_dimension = sum(dims[h].values())
    e_rank = columns - torus_dimension
    assert sum(k[0] for k in special) == e_rank
    a, b = len(special) - e_rank, len(first) - 2 * e_rank
    print(
        "N",
        n,
        "columns",
        columns,
        "linear rank",
        e_rank,
        "generic",
        ranks[h],
        "exact special",
        a,
        "exact mod parameter squared",
        b,
    )
    assert ranks[h] - a == 1
    assert 2 * ranks[h] - b == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    for n in (2, 3):
        first_orders(n)
    nilpotent(7, 3)
    for n, h in ((2, 4), (2, 5), (3, 3), (3, 4), (3, 5)):
        special, generic = check(n, 7, h)
        assert special == generic
