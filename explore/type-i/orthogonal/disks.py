"""Rank selection, reversal of the first disk and the existing five gauge terms."""

import json
import sys
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
from descendant_disk import operation, substitute


def sign(row):
    return (-1) ** sum(i > j for i, j in combinations(row, 2))


def check_reversal():
    retained = 0
    for k, level in product(range(8), range(5)):
        m = k + 2 * level
        symbol = operation(k, level)
        reversal = substitute(symbol, [((i, 1),) for i in reversed(range(m))])
        assert reversal == {z: (-1) ** comb(k, 2) * v for z, v in symbol.items()}
        # The spectator remains first. Transpose reverses the m other odd slots.
        overall = (-1) ** (m + 1 + comb(m, 2))
        keep = {z: overall * v for z, v in reversal.items()} == symbol
        assert keep == ((k + level) % 2 == 1)
        retained += keep
    print("first-disk reversal including divergence: 40 symbols,", retained, "retained")


def annulus(d):
    # A few Cartan elements, with the remaining roots zero. Count unordered
    # pairs of vector eigenvalues directly in the adjoint.
    n = 2**d
    q = d + 1
    for extra in (0, 2):
        for x in [(1, 0, 0), (1, -1, 2), (2, 3, 7)]:
            vals = list(x) + [-y for y in x]
            zeros = n + extra - len(vals)

            def trace(k, vals=vals):
                return sum(y**k for y in vals)

            wheel = Fraction(
                sum((y + z) ** q for y, z in combinations(vals, 2)) + zeros * trace(q),
                2,
            )
            exchange = 0
            for r in range(2, q // 2 + 1, 2):
                splits = comb(q, r) // (1 + int(2 * r == q))
                # With the last momentum fixed by conservation all r
                # choices of spectator give the same determinant sign.
                signs = [(-1) ** (r - 1 + j + d - j) for j in range(r)]
                assert signs == [1] * r
                exchange -= Fraction(splits * trace(r) * trace(q - r), 2)
            assert wheel + exchange == Fraction(extra * trace(q), 2)
    print(
        "dimension",
        d,
        "rank",
        n,
        "even split counts",
        [comb(q, r) // (1 + int(2 * r == q)) for r in range(2, q // 2 + 1, 2)],
    )


def label_maps(lengths):
    """All rotations, skew reflections and exchanges of equal trace factors."""
    words = []
    j = 0
    for length in lengths:
        words.append(tuple(range(j, j + length)))
        j += length
    assert j == 7
    for order in permutations(words):
        if list(map(len, order)) != list(lengths):
            continue
        factors = []
        for w in order:
            rotations = {}
            for j in range(len(w)):
                rot = w[j:] + w[:j]
                rotations[rot] = 1
                rotations[rot[::-1]] = (-1) ** len(w)
            factors.append(rotations.items())
        for terms in product(*factors):
            labels = sum((z[0] for z in terms), ())
            yield labels, sign(labels) * prod(z[1] for z in terms)


def soft(lengths, first, second):
    # For six conserved remaining momenta use the omitted label to
    # reduce both minors to the determinant of the first five.
    values = [0] * 7
    for labels, s in label_maps(lengths):
        for zero in range(7):
            v = s
            for minor in (first, second):
                row = tuple(labels[i] for i in minor)
                if zero in row:
                    v = 0
                    break
                (missing,) = set(range(7)) - set(row) - {zero}
                v *= sign(row + (missing,))
            values[zero] += v
    return tuple(values)


def gauge():
    single = json.loads((HERE / "single_trace_preimages.json").read_text())
    multiple = json.loads((HERE / "multitrace_preimages.json").read_text())
    terms = {}
    for argument, c in single["pure_gauge_preimages"]:
        terms[tuple(map(tuple, argument))] = Fraction(c)
    for power, argument, c in multiple["pure_gauge_preimages"]:
        key = tuple(map(tuple, argument))
        terms[key] = terms.get(key, 0) + 32**power * Fraction(c)
    assert len(terms) == 5
    sums = {}
    for args, value in terms.items():
        labels = args[0]
        result = soft(*args)
        print("trace lengths", labels, str(value), "soft entries", result)
        total = sums.setdefault(labels, [0] * 7)
        for j, v in enumerate(result):
            total[j] += v * value
    assert all(not any(y) for y in sums.values())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for d in range(3, 12, 2):
        annulus(d)
    check_reversal()
    gauge()
