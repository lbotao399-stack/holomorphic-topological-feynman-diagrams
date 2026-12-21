"""Split positive jets in an orthogonal single trace, with distinct derivative labels."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import comb


def sign(word):
    return (-1) ** sum(i > j for i, j in combinations(word, 2))


def project(word):
    """Cyclic rotation of odd slots, then skew transpose with odd reversal."""
    n = len(word)
    if n == 1:
        return (), 0
    j = word.index(min(word))
    row = word[j:] + word[:j]
    s = (-1) ** (j * (n - 1))
    reflected = row[:1] + row[:0:-1]
    if reflected < row:
        return reflected, s * (-1) ** (n + comb(n - 1, 2))
    return row, s


@cache
def partitions(n):
    """Unordered partitions of n distinct derivatives, one nonempty set per slot."""
    if n == 0:
        return ((),)
    bit = 1 << (n - 1)
    ans = []
    for row in partitions(n - 1):
        ans.append(row + (bit,))
        for i, x in enumerate(row):
            ans.append(row[:i] + (x + bit,) + row[i + 1 :])
    return tuple(ans)


def basis(n, r):
    words = set()
    for sets in partitions(n):
        if len(sets) == r and r > 1:
            for perm in permutations(sets[1:]):
                w, s = project(sets[:1] + perm)
                assert s
                words.add(w)
    return sorted(words)


@cache
def differential(word):
    out = Counter()
    for i, mask in enumerate(word):
        first = (mask - 1) & mask
        while first:
            row, s = project(word[:i] + (first, mask - first) + word[i + 1 :])
            out[row] += (-1) ** i * s
            first = (first - 1) & mask
    return {w: v for w, v in out.items() if v}


def currents(n, r):
    """Choose a wedge, alternate its derivatives, then differentiate the entire trace."""
    for chosen in combinations(range(n), r):
        out = Counter()
        remaining = sorted(set(range(n)) - set(chosen))
        for ordered in permutations(chosen):
            s = sign(ordered)
            for places in product(range(r), repeat=n - r):
                masks = [1 << j for j in ordered]
                for j, k in zip(remaining, places, strict=True):
                    masks[k] += 1 << j
                row, t = project(tuple(masks))
                out[row] += s * t
        yield {w: v for w, v in out.items() if v}


def check_closed(columns):
    for col in columns:
        out = Counter()
        for w, v in col.items():
            for x, c in differential(w).items():
                out[x] += v * c
        assert not any(out.values())


def rank(columns):
    reduced = {}
    for col in columns:
        v = {w: Fraction(a) for w, a in col.items()}
        while v:
            w = min(v)
            a = v[w]
            if w not in reduced:
                reduced[w] = {i: b / a for i, b in v.items()}
                break
            for i, b in reduced[w].items():
                v[i] = v.get(i, 0) - a * b
                if not v[i]:
                    del v[i]
    return len(reduced)


def run(n):
    rows = []
    previous = []
    for r in range(1, n + 1):
        words = basis(n, r)
        if r > 1:
            for w in words:
                col = differential(w)
                for v in (w[1:] + w[:1], w[::-1]):
                    x, s = project(v)
                    assert x == w and differential(v) == {
                        k: s * b for k, b in col.items()
                    }
        outgoing = [differential(w) for w in words]
        generators = list(currents(n, r))
        check_closed(previous + generators)
        dim = comb(n - 1, r - 1) if r % 2 == 0 else 0
        a, b = rank(previous), rank(outgoing)
        assert rank(generators) == dim
        assert rank(previous + generators) == a + dim == len(words) - b
        rows.append((len(words), a, b, dim))
        previous = outgoing
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(
        "labels, (dimension, incoming rank, outgoing rank, current classes) by length"
    )
    for n in range(1, 7):
        print(n, *run(n))
