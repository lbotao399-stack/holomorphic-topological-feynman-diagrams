"""Independent orbit character, maximal wedge and five-translation checks."""

from collections import Counter
from itertools import combinations, permutations, product
import json


def wedge_sign(seq):
    if len(set(seq)) != len(seq):
        return 0
    return (-1) ** sum(seq[i] > seq[j] for i, j in combinations(range(len(seq)), 2))


def translations():
    # Bracket a translation into each possible linear matrix entry.
    # Reorder the resulting translation (leftmost) in the remaining wedge.
    tests = 0
    for word in permutations(range(5)):
        for i, j in product(range(5), repeat=2):
            a = word.index(i)
            out = (j,) + word[:a] + word[a + 1 :]
            assert (-1) ** a * wedge_sign(out) == (i == j) * wedge_sign(word)
            tests += 1
    return tests


def normal():
    """Compute SL3 invariants in Sym^k(Λ²M) times the radical cochains."""
    result = []
    for k in range(13):
        for a in range(7):
            if (2 * k + a) % 3:
                continue
            det = (2 * k + a) // 3
            weights = Counter()
            for entries in combinations(product((-1, 1), range(3)), a):
                h = sum(t for t, _ in entries)
                v = Counter(i for _, i in entries)
                for i in range(k + 1):
                    for j in range(k + 1 - i):
                        # Sym^k of the dual triplet times the determinant.
                        w = (v[0] + k - i, v[1] + k - j, v[2] + i + j)
                        weights[h, w] += 1
            char = []
            for h in range(-a, a + 1):
                multiplicity = sum(
                    wedge_sign(p) * weights[h, tuple(det - j + p[j] for j in range(3))]
                    for p in permutations(range(3))
                )
                assert multiplicity >= 0
                char.extend([h] * multiplicity)
            if char:
                result.append([k, a, char])
    assert {(k, a) for k, a, _ in result} == {
        (k, k + 3 * j) for k in range(3) for j in range(3 - k)
    }
    assert result[-1] == [2, 2, [0]]
    return result


def bracket(degree):
    # Chevalley boundary of the exterior product of Hamiltonian monomials.
    basis = [(i, d - i) for d in range(1, degree + 1) for i in range(d + 1)]
    out = Counter()
    for i, j in combinations(range(len(basis)), 2):
        a, b = basis[i]
        c, d = basis[j]
        coeff = a * d - b * c
        new = (a + c - 1, b + d - 1)
        if not coeff or new == (0, 0):
            continue
        word = [new] + [x for k, x in enumerate(basis) if k != i and k != j]
        out[tuple(sorted(word))] += (-1) ** (i + j - 1) * wedge_sign(word) * coeff
    test = tuple(
        sorted(
            [(degree - 1, degree - 1)]
            + [x for x in basis if x not in ((degree, 0), (0, degree))]
        )
    )
    assert abs(out[test]) == degree**2
    return dict(
        top_hamiltonian_degree=degree,
        terms=sum(x != 0 for x in out.values()),
        chosen_coefficient=out[test],
    )


def main():
    chars = normal()
    tests = 0
    candidates = []
    for d, D in product(range(8, 41), range(2, 101)):
        for k, a, char in chars:
            # Solve the two uncompacted grading equations.
            r, rem = divmod(6 * (5 * D - 20) + 30 + 10 * k + 5 * a, 15)
            assert not rem
            length = d + 5 * D - 12 + a - 2 * r
            tests += 1
            if length <= 5 + (r + 6) // 2:
                assert d == 8 and k == a == 2 and char == [0] and length == D + 6
                if 3 <= D <= 8:
                    h = Counter(sum(s) for s in combinations(range(-4, 5, 2), D - 3))
                    if h[0] > h[2]:
                        candidates.append([d, D, length])
    assert candidates == [[8, 3, 9], [8, 8, 14]]
    return dict(
        translation_checks=translations(),
        normal=chars,
        degree_checks=tests,
        candidates=candidates,
        boundaries=[bracket(3), bracket(4)],
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
