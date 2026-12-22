"""Check fifth-order descent and the sixth-order residual, with signed vertices."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path

PATHS = Path(__file__).resolve().parent / "wall" / "paths"


def contacts(k):
    signs = (1, 1, 1, -1, -1, 1)
    names = ("I", "J", "K", "B", "C", "I5")
    result = {}
    for loops in range(0, 2 * (k // 3) + 1, 2):
        v, edges = 5 * loops + 2, 6 * loops + 1
        left = k - 3 * (loops // 2)
        assert v - edges == 1 - loops
        for slots in range(min(v, left) + 1):
            if loops == 0 and slots != 2:
                continue  # Q_g on the new coefficient is kept on the left.
            for marks in combinations_with_replacement(range(1, 6), slots):
                if sum(marks) != left:
                    continue
                factors = (0,) * (v - slots) + marks
                assert sum(3 + 2 * j for j in factors) - 2 * edges == 4 + 2 * k
                assert (
                    sum(10 * j - 5 for j in factors) + 5 * edges + 10 * loops
                    == 10 * k - 5
                )
                power = sum(j % 3 for j in marks)
                triples = power // 3
                assert sum(j // 3 for j in marks) + loops // 2 + triples == k // 3
                multiplicity = prod(factorial(c) for c in Counter(factors).values())
                labelings = factorial(v) // multiplicity
                taylor = factorial(v) // factorial(v - slots)
                coef = Fraction(labelings * prod(signs[j] for j in marks), taylor)
                # w_i = 1 + 2 a_i. Every edge consumes one potential.
                for a in range(sum(1 + j for j in factors) + 1):
                    w = v + 2 * a - edges
                    if w < 1 or w > 4 + 2 * k:
                        continue
                    assert w % 2 == 1
                    assert (
                        a + triples + sum(j // 3 for j in marks)
                        == k // 3 + (w - 1) // 2
                    )
                term = tuple(names[j] for j in marks)
                result[loops, term] = coef, triples
                print(k, v, edges, term, "coefficient", coef, "calibrations", triples)
    return result


def transfer(k):
    power = 2 * k
    cutoff = 2 * k - 1
    for m in range(power + 1):
        for w in range((m + 1) % 2, m + 4, 2):
            n = (m + w - 1) // 2
            if m <= power - 2:
                assert n <= cutoff
    # No previously unmatched odd power can enter an even equation.
    for loops in range(0, 2 * (k // 3) + 1, 2):
        left = power - 3 * loops
        for first in range(7, left + 1, 2):
            assert left - first in (1, 3, 5)
    for w in range(1, power + 4, 2):
        h = power + 3 - w
        n = (power + w - 1) // 2
        d = 5 * n + h - w
        p = power - 3
        assert 2 * d - 2 * (h + w) - w == 5 * (power - 1)
        assert d + 1 == 5 * n + h + 1 - w
        if h:
            assert d + 2 == 5 * (n + 1) + h - 1 - (w + 2)
        exponent = k // 3 + (w - 1) // 2
        assert exponent >= 0
        if n > cutoff:
            assert h + 6 <= 7 or (h + 6 == 8 and w <= p + 6 and (w - p) % 2 == 0)
        else:
            assert h + 1 >= 5
        print(k, w, h, exponent, d, n, "tail" if n > cutoff else "wall test")


def certificates():
    def lines(name):
        return (PATHS / (name + ".log")).read_text().splitlines()

    assert lines("determinant")[-1] == "rank 20 of 20"
    rows = []
    for line in lines("frame"):
        if line.startswith("("):
            given, needed, width, rank = map(int, line.split(" input ")[1].split()[::2])
            # For the two diagonal invariants subtract the weight-one space.
            subtract = {320: 294, 304: 284}.get(given, 0)
            assert given - subtract == needed == width - rank
            rows.append((width, rank, needed))
    aggregate = tuple(map(sum, zip(*rows, strict=True)))
    assert (len(rows), aggregate) == (54, (137330, 136686, 644))
    print("ninth trace", len(rows), aggregate)
    c4, c5, p, q = lines("spin-rank")[-4:]
    assert c4.endswith("141 14743 14743")
    assert c5.split()[2:] == p.split()[4:] == q.split()[4:] == ["399", "52", "13"]
    assert p.split()[2] == "1009" and q.split()[2] == "997"
    secondary = lines("spin-secondary")
    for row in secondary[2:5]:
        _, cols, rank = map(int, row.split())
        assert cols == rank
    tests = [tuple(map(int, r.split())) for r in secondary[6:]]
    assert len(tests) == 7
    assert all(0 <= before <= after == dim for _, _, dim, before, after in tests)
    print("spinor", c4, c5, "secondary", len(tests))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    print("order vertices edges marks")
    assert contacts(5) == {
        (0, ("J", "C")): (-1, 0),
        (0, ("K", "B")): (-1, 0),
        (2, ("K",)): (1, 0),
        (2, ("J", "J")): (Fraction(1, 2), 0),
    }
    assert contacts(6) == {
        (0, ("J", "I5")): (1, 1),
        (0, ("K", "C")): (-1, 1),
        (0, ("B", "B")): (Fraction(1, 2), 0),
        (2, ("B",)): (-1, 0),
        (2, ("J", "K")): (1, 1),
        (2, ("J", "J", "J")): (Fraction(1, 6), 1),
        (4, ()): (1, 0),
    }
    print("order w h exponent d n")
    transfer(5)
    transfer(6)
    certificates()
