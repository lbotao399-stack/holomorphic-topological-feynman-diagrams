"""Label and colour the marked spin paths in the third and second derivatives."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial


def vertex_fraction(orbit):
    """Count signed permutations of the two ordered pairs at fixed flags."""
    valid = 0
    for assignment in permutations(range(4)):
        if tuple(orbit[i] for i in assignment) != (0, 0, 1, 1):
            continue
        # Alternating coefficient and reordering of the four odd inputs.
        sign = (-1) ** sum(
            assignment[i] > assignment[j] for i, j in combinations(range(4), 2)
        )
        valid += sign * sign
    return Fraction(valid, factorial(2) ** 2)


def test_core(name, edges, external, target, expected):
    """Use M for the mark and J for the opposite Jacobi vertex.

    An external flag is entered as an additional edge with endpoint '*'.
    The far end of each other edge is an ordinary internal vertex. For the
    changed arm the single bivalent site carrying that flag is retained.
    """
    vertices = set("".join(edges))
    assert all(a != b for a, b in edges)
    all_edges = edges + [v + "*" for v in external]
    total = Counter()
    for spin in product((0, 1), repeat=len(edges)):
        types = spin + (1,) * len(external)
        spin_edges = [edge for edge, yes in zip(all_edges, types, strict=True) if yes]
        incidence = Counter("".join(spin_edges))
        if incidence["M"] != 4 or ("J" in vertices and incidence["J"] != 4):
            continue
        if any(incidence[v] not in (0, 2) for v in vertices - {"M", "J"}):
            continue
        colours = 0
        for c in product((0, 1), repeat=len(spin_edges)):
            at = {
                v: [c[i] for i, edge in enumerate(spin_edges) if v in edge]
                for v in vertices | {"*"}
            }
            if any(at["*"]) or sum(at["M"]) != 2:
                continue
            if any(len(set(at[v])) > 1 for v in vertices - {"M", "J"}):
                continue
            if "J" in vertices:
                # Exactly one of three partitions in the Jacobi sum survives.
                assignments = 0
                for j in range(1, 4):
                    first = {0, j}
                    second = set(range(4)) - first
                    assignments += all(
                        len({at["J"][i] for i in pair}) == 1 for pair in (first, second)
                    )
                assert assignments == 1
            colours += vertex_fraction(at["M"])
        total[colours] += 1
    assert total == {target: expected}
    print(name, "spin patterns", expected, "labelled assignments per pattern", target)


def check_grades():
    pairs = 0
    for order in range(66):
        for grade in range(-60, 7):
            ends = 17 - grade + 2 * order
            if ends % 2:
                continue
            m = ends // 2
            for u in range(order + 1):
                if (m - u) % 2 == 0:
                    continue
                pairs += 1
                assert m - u >= 7
                # Hexagon, cubic pair, Jacobi pair, interior theta.
                assert m > max(5, 5 + u, 5 + u, 6 + u)
                # Full covariant semidirect differential in either pair.
                for drop in range(1, u + 1):
                    for change in (-1, 0, 1):
                        assert m + change - (u - drop) >= 7
    print("signed local grades -60..6 and orders 0..65, allowed symbols", pairs)


if __name__ == "__main__":
    test_core("G", ["ML", "ML"], "MM", 1, 1)
    test_core("theta interior", ["ML", "MR", "LR", "LR"], "MM", 1, 2)
    test_core("theta endpoint", ["MR", "MR", "MR"], "MM", 1, 3)
    test_core("theta changed arm", ["MR", "MR", "MV", "VR"], "MV", 1, 1)
    test_core("two cubic endpoints", ["ML", "ML", "MR", "MR", "LR"], "", 2, 1)
    test_core("opposite Jacobi", ["MJ"] * 4, "", 6, 1)
    dim = 256
    assert Fraction(2 * dim**2, 4) == Fraction(dim**2, 2)
    assert Fraction(2 * dim, 4) == 128  # outer pure trace on the intermediate pair
    assert Fraction(6, 4 * 3) == Fraction(1, 2)
    assert Fraction(dim**2, 2 * 2) == 128**2  # parallel root
    assert Fraction(dim, 2) == 128  # crossing
    print("trace factors on the parallel and crossed roots", 128**2, 128)
    check_grades()
