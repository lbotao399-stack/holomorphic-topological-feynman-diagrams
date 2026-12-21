"""Signed equivariant transgression in the free trace algebra. No dependencies."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

# A is odd. X=xi, F=dA are even. The total differential is q_xi+(-1)^parity d.
D = {"A": [(1, "AA"), (1, "X"), (-1, "F")], "X": [], "F": [(1, "AF"), (-1, "FA")]}


def differential(terms):
    out = Counter()
    for w, value in terms.items():
        for i, letter in enumerate(w):
            for sign, image in D[letter]:
                out[w[:i] + image + w[i + 1 :]] += sign * value
            if letter == "A":
                value = -value
    return {w: v for w, v in out.items() if v}


def commutator(a, terms):
    out = Counter()
    for w, value in terms.items():
        out[a + w] += value
        out[w + a] -= value
    return {w: v for w, v in out.items() if v}


def beta(i, j):
    return Q(factorial(i) * factorial(j), factorial(i + j + 1))


def signed_trace(w):
    """Used on even words only. Each A rotated past the rest contributes -1."""
    assert not w.count("A") % 2
    first = min(w[i:] + w[:i] for i in range(len(w)))
    positions = [j for j in range(len(w)) if w[j:] + w[:j] == first]
    signs = {(-1) ** w[:j].count("A") for j in positions}
    return first, 0 if len(signs) == 2 else signs.pop()


def expand(m):
    # Expand CS first, apply D with graded signs, then take cyclic coinvariants.
    cs = Counter()
    for slots in product(("AA", "F", "X"), repeat=m - 1):
        a, f, x = map(slots.count, ("AA", "F", "X"))
        cs["A" + "".join(slots)] = -m * (-1) ** a * beta(a + f, a + x)
    raw = differential(cs)
    trace = Counter()
    for w, v in raw.items():
        t, sign = signed_trace(w)
        trace[t] += sign * v
    assert {w: v for w, v in trace.items() if v} == {"F" * m: 1, "X" * m: -1}
    print("raw signed trace", m, "CS words", len(cs), "D words", len(raw), "residual 0")


def all_words(m):
    # DG=t[A,G]. After cyclically moving the last odd A past the first,
    # D CS=m int Tr((F-X+(2t-1)AA)G^(m-1)) dt. Average over m rotations.
    # Every word with the same numbers of the three even blocks has one coefficient.
    total = 0
    for a in range(m + 1):
        for f in range(m - a + 1):
            x = m - a - f
            c = Q(0)
            if a:
                c += (
                    a
                    * (-1) ** (a - 1)
                    * (2 * beta(a + f, a - 1 + x) - beta(a - 1 + f, a - 1 + x))
                )
            if f:
                c += f * (-1) ** a * beta(a + f - 1, a + x)
            if x:
                c -= x * (-1) ** a * beta(a + f, a + x - 1)
            assert c == (f == m) - (x == m)
            total += comb(m, a) * comb(m - a, f)
    assert total == 3**m
    if m >= 6 and m % 2 == 0:
        a = m - 6
        disk = m * (-1) ** a * beta(a + 5, a) / factorial(m)
        assert disk == Q(factorial(a), factorial(2 * m - 6))
    print(
        "degree",
        m,
        "even-block words",
        total,
        "count triples",
        comb(m + 2, 2),
        "residual 0",
    )


if __name__ == "__main__":
    for letter in D:
        assert differential(differential({letter: 1})) == commutator("X", {letter: 1})
    # Degree at most three in t, so four distinct substitutions suffice.
    for t in (0, 1, 2, 3):
        g = {"X": 1 - t, "F": t, "AA": -t * (1 - t)}
        assert differential(g) == commutator("A", {k: t * v for k, v in g.items()})
    print("D^2=[X,-] and DG=t[A,G] in free words")
    for m in (2, 3, 6, 8):
        expand(m)
    for m in (2, 6, 8, 12, 14, 18, 20, 24, 30):
        all_words(m)
