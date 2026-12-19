"""Formal quantum ranks in the two abelian Gaiotto--Tomasiello models."""

from collections import Counter
from fractions import Fraction
from itertools import product
from flint import fmpq, fmpq_poly

from jets import (
    CHARGES,
    Theory,
    Engine,
    basis,
    kernels,
    R,
    padd,
    psum,
    pscale,
    cohomology,
    ranks,
)


def active(table, quartic):
    # Parameter point for rank only. See levels.md for the invertible
    # change of variables relating all nonzero coefficients.
    multiplets = [(1, [{(0, 0): q}], 0) for q in CHARGES]
    W = {}
    if quartic:
        for i, j in product(range(2), repeat=2):
            key = ((i, 0), (i + 2, 0), (j, 0), (j + 2, 0))
            W[key] = Fraction(1, 2)
    return Engine(Theory(1, {}, multiplets, W=W, kappa=1), table, M=2)


def rational(value):
    return fmpq(value.numerator, value.denominator)


def formal_rank(cols):
    # Columns over Q[t], t=hbar^2/(16 pi^2) in the hatted convention.
    # Fraction-free elimination. A rank comparison with t=0 rules out
    # all t-primary torsion when the two ranks coincide.
    pivots = {}
    for low, high in sorted(cols, key=lambda pair: (bool(pair[1]), len(pair[0]))):
        row = {
            i: fmpq_poly([rational(low.get(i, 0)), rational(high.get(i, 0))])
            for i in low.keys() | high.keys()
        }
        while row:
            j = min(row)
            if j not in pivots:
                if row[j].degree() == 0:
                    inv = 1 / row[j][0]
                    row = {i: a * inv for i, a in row.items()}
                pivots[j] = row
                break
            old = pivots[j]
            c = row[j]
            if old[j] != 1:
                row = {i: v * old[j] for i, v in row.items()}
            for i, v in old.items():
                padd(row, i, -c * v)
    return len(pivots)


def check(engine, weight):
    words = basis(engine, weight)
    low = {w: engine.Q0_mono(w) for w in words}
    high = {w: engine.Q2_mono(w) for w in words}

    def apply(table, polynomial):
        return psum(*(pscale(table[w], c) for w, c in polynomial.items()))

    for w in words:
        assert not apply(low, low[w])
        assert not psum(apply(low, high[w]), apply(high, low[w]))
        assert not apply(high, high[w])
    tree = cohomology(words, list(low.values()))
    counts = Counter(R(w) for w in words)
    assert all(R(u) == R(w) + 1 for w in words for u in high[w])
    parity = {w: engine.A.mono_parity(w) for w in words}
    assert all(
        parity[u] != parity[w] for w in words for u in low[w].keys() | high[w].keys()
    )
    by_parity = Counter(parity.values())
    for r in sorted(counts):
        block = [(low[w], high[w]) for w in words if R(w) == r]
        rank = formal_rank(block)
        assert rank == ranks(col for col, _ in block), (weight, r, rank, tree)
        counts[r] -= rank
        counts[r + 1] -= rank
        for f in (0, 1):
            by_parity[f] -= rank
    assert tree == {i: d for i, d in counts.items() if d}
    assert min(by_parity.values()) >= 0 and sum(by_parity.values()) == sum(
        tree.values()
    )
    signed = by_parity[0] - by_parity[1]
    assert signed == [1, 4, 1, 4, 7, -12, 26, -16][weight // 2]
    print(
        "4J",
        weight,
        "one-factor words",
        len(words),
        "Q2 nonzero",
        sum(map(bool, high.values())),
        "H by R",
        tree,
        "total",
        sum(tree.values()),
        "even odd",
        by_parity[0],
        by_parity[1],
        "signed",
        signed,
        flush=True,
    )
    return sum(tree.values())


def test():
    table = kernels()
    for quartic in (False, True):
        eng = active(table, quartic)
        print("quartic", quartic)
        dimensions = [check(eng, w) for w in range(2, 15, 2)]
        assert dimensions == (
            [4, 9, 20, 41, 78, 140, 234] if quartic else [4, 17, 44, 103, 228, 476, 928]
        )
    print("All three square coefficients zero and formal ranks equal to tree ranks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    test()
