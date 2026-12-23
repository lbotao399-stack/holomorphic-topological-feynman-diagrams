"""Double truncation, contacts and form-degree tests for sixth.md."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb, factorial, prod


def truncation():
    ninth = []
    tenth = []
    eleventh = []
    for m in range(13):
        for arity in [3 + m, 4 + m]:
            kept = []
            for w in range(arity + 1):
                h = arity - w
                if (m + w - 1) % 2:
                    continue
                n = (m + w - 1) // 2
                assert 0 <= n <= m + 1
                if n > 11:
                    assert m > 10
                    continue
                kept.append(w)
                if n == 11:
                    if arity == m + 4:
                        eleventh.append((m, h, w))
                        assert h <= 5
                    else:
                        assert h <= 4
                if n == 10:
                    if arity == m + 4:
                        tenth.append((m, h, w))
                        assert h <= 7
                    else:
                        assert h <= 6
                if n == 9:
                    if arity == m + 4:
                        ninth.append((m, h, w))
                        assert h <= 9
                    else:
                        assert h <= 8
            if m in (8, 10, 12):
                assert kept == list(range(1, min(arity + 1, 24 - m), 2))
    assert ninth == [(8, 1, 11), (9, 3, 10), (10, 5, 9), (11, 7, 8), (12, 9, 7)]
    assert tenth == [(9, 1, 12), (10, 3, 11), (11, 5, 10), (12, 7, 9)]
    assert eleventh == [(10, 1, 13), (11, 3, 12), (12, 5, 11)]
    print("n=9 defects (m,h,w)", ninth)
    print("n=10 defects (m,h,w)", tenth)
    print("n=11 defects (m,h,w)", eleventh)
    for m in (8, 10, 12):
        assert m + 3 >= 8 and m - 1 >= 2
        effects = set()
        for loops in (0, 2, 4):
            for other in range(0, 13, 2):
                if m + 3 * loops + other <= 12:
                    effects.add(m + 3 * loops + other)
        assert effects == set(range(m, 13, 2))
        print("Ward comparison", m + 3, 5 * (m - 1), "even powers", sorted(effects))


def insertions():
    # Distribute the auxiliary degree among *all* vertices before using parity.
    signs = {0: 1, 2: 1, 4: 1, 6: -1, 8: -1, 10: 1}
    names = {2: "J", 4: "K", 6: "B", 8: "C", 10: "I5"}
    terms = {}
    for loops in (0, 2, 4):
        v, e = 5 * loops + 2, 6 * loops + 1
        for slots in range(1 + min(v, (12 - 3 * loops) // 2)):
            for marks in combinations_with_replacement(range(2, 12), slots):
                if sum(marks) + 3 * loops != 12 or set(marks) & {3, 5}:
                    continue
                assert all(m % 2 == 0 for m in marks)
                factors = (0,) * (v - slots) + marks
                assert sum(m + 3 for m in factors) - 2 * e == 16
                sym = prod(factorial(r) for r in Counter(marks).values())
                coef = Fraction(prod(signs[m] for m in marks), sym)
                power = sum(m // 2 % 3 for m in marks)
                assert power in (0, 3)
                triples = power // 3
                assert triples + loops // 2 + sum(m // 6 for m in marks) == 2
                term = (loops, tuple(names[m] for m in marks))
                assert term not in terms
                terms[term] = coef, triples
                # Use every distribution of cubic and marked form counts.
                ways = Counter({(0, 0, 0, 0): 1})
                for m in factors:
                    nxt = Counter()
                    for (w, n, g, deriv), number in ways.items():
                        for wi in range(1, m + 4, 2):
                            ni = (m + wi - 1) // 2
                            power = m // 6 + (wi - 1) // 2
                            di = 5 * ni + m + 3 - 2 * wi
                            nxt[w + wi, n + ni, g + power, deriv + di] += number
                    ways = nxt
                assert sum(ways.values()) == prod(m // 2 + 2 for m in factors)
                for (w, n, g, deriv), number in ways.items():
                    w -= e
                    if not 1 <= w <= 16:
                        continue
                    n += loops
                    assert w % 2 == 1 and 2 * n == 11 + w
                    assert g + triples == 2 + (w - 1) // 2
                    assert deriv + 5 * loops == 5 * n + 16 - 2 * w
                    assert (n <= 11) == (w in (1, 3, 5, 7, 9, 11))
                    if loops == 4:
                        assert number == comb(22, (w + 3) // 2)
                print(
                    "vertices edges marks coefficient calibrations",
                    v,
                    e,
                    term[1],
                    coef,
                    triples,
                )
    assert terms == {
        (0, ("J", "I5")): (1, 1),
        (0, ("K", "C")): (-1, 1),
        (0, ("B", "B")): (Fraction(1, 2), 0),
        (2, ("B",)): (-1, 0),
        (2, ("J", "K")): (1, 1),
        (2, ("J", "J", "J")): (Fraction(1, 6), 1),
        (4, ()): (1, 0),
    }


def equations():
    print("w input-h defect-h n derivatives g-power ordinary-vector-degree")
    for w in range(1, 16, 2):
        h = 15 - w
        n = (2 * w + h - 4) // 2
        deriv = 5 * n + h - w
        g = 2 + (w - 1) // 2
        assert deriv == 43 + (w - 1) // 2
        assert 2 * deriv - 2 * (h + w) - w == 55
        assert (n <= 11) == (w <= 11)
        # A form-raising Ward variation carries one extra cubic coupling.
        if w < 15:
            assert g + 1 == 2 + (w + 1) // 2
        if h:
            assert 5 * (n + 1) + h - 1 - (w + 2) == deriv + 2
        ordinary = h + 1 + 5
        assert ordinary + w == 21
        if w >= 13:
            assert ordinary <= 7 or (ordinary == 8 and w <= 9 + 6 and w % 2 == 1)
        else:
            assert ordinary > 8
        print(w, h, h + 1, n, deriv, g, ordinary)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    truncation()
    insertions()
    equations()
    assert comb(5, 2) == 10
    assert 55 // 5 == 11 and 16 + 5 == 21 and 55 - 10 == 45
    print("constant two-form actions", comb(5, 2), "comparison", (16, 55), (21, 45))
    for loops in (2, 4):
        v, e = 5 * loops + 2, 6 * loops + 1
        assert 2 * e > 2 * v and 5 * (e - 1) == 6 * (v - 2)
        print("loop number, bivalent product degree", loops, 5 * (e - 1))
