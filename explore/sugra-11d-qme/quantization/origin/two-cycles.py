"""Integral normal cycles and their dual cubic cochains on both exceptional spectra."""

import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from resonances import check as rank_check
from resonances import support


def ordered(word):
    if len(set(word)) != len(word):
        return 0, ()
    labels = tuple((i + j, i) for i, j in word)
    s = (-1) ** sum(labels[i] > labels[j] for i, j in combinations(range(len(word)), 2))
    return s, tuple(sorted(word, key=lambda x: (sum(x), x[0])))


def boundary(word):
    vec = Counter()
    for x, y in combinations(range(len(word)), 2):
        (i, j), (u, v) = word[x], word[y]
        coeff = i * v - j * u
        if not coeff:
            continue
        sign, term = ordered(
            ((i + u - 1, j + v - 1),) + word[:x] + word[x + 1 : y] + word[y + 1 :]
        )
        if sign:
            vec[term] += (-1) ** (x + y) * coeff * sign
    return {k: v for k, v in vec.items() if v}


def simple(n):
    modes, _, _, occ = support(n, 4)
    data = {u: [] for u in (2, 3, 4)}
    for z in occ:
        if max(z) == 1 and sum(z) in data:
            data[sum(z)].append(tuple(modes[i] for i, c in enumerate(z) if c))
    return data


def polyrows(data):
    return [[boundary(w).get(c, 0) for c in data[len(w) - 1]] for w in data[3]]


def rref(rows):
    rows = [[Fraction(v) for v in row] for row in rows]
    count = 0
    pivots = []
    for j in range(len(rows[0])):
        k = next((k for k in range(count, len(rows)) if rows[k][j]), None)
        if k is None:
            continue
        rows[count], rows[k] = rows[k], rows[count]
        rows[count] = [a / rows[count][j] for a in rows[count]]
        for u in range(len(rows)):
            if u != count and rows[u][j]:
                rows[u] = [a - rows[u][j] * b for a, b in zip(rows[u], rows[count])]
        count += 1
        pivots.append(j)
    return rows[:count], pivots


def action(word, step):
    out = Counter()
    for pos, (i, j) in enumerate(word):
        coeff = j if step == 1 else i
        if not coeff:
            continue
        term = word[:pos] + ((i + step, j - step),) + word[pos + 1 :]
        sign, w = ordered(term)
        if sign:
            out[w] += coeff * sign
    return out


def check(n):
    data = simple(n)
    if n == 3:
        coefficients = [-5, 2, -3, 0, -5, -2, 3, 4]
    else:
        coefficients = []
        for (i, j), (u, v), w in data[3]:
            assert i + j == u + v == 4 and w == (7 - i - u, i + u - 1)
            coefficients.append((-1) ** (i + u) * comb(4, i) * comb(4, u) * (u - i))
        common = gcd(*coefficients)
        coefficients = [k // common for k in coefficients]
        for step in (-1, 1):
            out = Counter()
            for a, w in zip(coefficients, data[3], strict=True):
                out.update({z: a * k for z, k in action(w, step).items()})
            assert not any(out.values())
    assert len(coefficients) == len(data[3])
    matrix = polyrows(data)
    assert all(
        not sum(a * b for a, b in zip(coefficients, col, strict=True))
        for col in zip(*matrix, strict=True)
    )
    incoming = [[boundary(w).get(v, 0) for v in data[3]] for w in data[4]]
    assert all(
        sum(a * b for a, b in zip(row, col, strict=True)) == 0
        for row in incoming
        for col in zip(*matrix, strict=True)
    )
    before = len(rref(incoming)[1])
    after = len(rref(incoming + [coefficients])[1])
    outgoing = len(rref(matrix)[1])
    assert after == before + 1
    assert len(coefficients) - before - outgoing == {2: 2, 3: 1}[n]
    if n == 2:
        gamma = [
            Fraction(4 * (i - j) * (-1) ** (i + j - 1), comb(6, i + j - 1))
            for (i, _), (j, _), _ in data[3]
        ]
    else:
        gamma = [0, 1, 0, 0, -1, 0, 0, 0]
    assert all(
        sum(a * b for a, b in zip(row, gamma, strict=True)) == 0 for row in incoming
    )
    pairing = sum(a * b for a, b in zip(coefficients, gamma, strict=True))
    assert pairing == {2: 28, 3: 7}[n]
    for word in data[3]:
        assert sum(sum(z) - 2 for z in word) == 8
    print("cubic coefficients", *gamma, "pairing", pairing)
    print(
        "N",
        n,
        "degree 3",
        len(coefficients),
        "boundary ranks",
        outgoing,
        before,
        "with cycle",
        after,
    )
    for a, w in zip(coefficients, data[3], strict=True):
        if a:
            print(a, *w)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    for n in (2, 3):
        check(n)
        assert rank_check(n, 4, 3) == {2: (1, 1), 3: (4, 4)}[n]
