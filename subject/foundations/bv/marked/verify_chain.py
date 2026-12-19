"""Field-level test of the marked product in an interacting cotangent theory."""

from fractions import Fraction
from math import factorial

from verify_marked import Graph, bv, wick
import htk


def polygon(words, labels, pairs, parity, h):
    # Every physical remaining letter is the odd ghost g. Tag its copies
    # before alternating the derivatives. The root is the last vertex.
    positions = {k: i for i, row in enumerate(words) for k in row}
    ends = {k: (j, e) for j, edge in enumerate(pairs) for e, k in enumerate(edge)}
    edges = [tuple(positions[k] for k in pair) for pair in pairs]
    g = Graph(len(words), edges)
    assert g.loops == 1 and g.tight(h)
    inputs = [[ends.get(k, k) for k in row] for row in words]
    signs = {ends.get(k, k): parity[k] for k in positions}
    sign, surviving = wick(inputs, range(len(pairs)), signs)
    sign *= bv.perm_sign([k for k in surviving if parity[k]])
    momenta = [[Fraction(int(v == p)) for p in range(h)] for v in labels]
    value = htk.kernel_exact(g, momenta, T=0, check=1)
    # Permuting distinct interaction vertices cancels their factorial.
    # Assigning the h different derivatives to the identical odd ghosts
    # gives h! equally signed contributions.
    return sign * value * factorial(h)


def test(h, extra):
    parity = {}
    e = (h + 1) % 2
    # c_i even, b_i parity e, g odd. Integer tags 0..h-1 denote g.
    for j in range(h + 1):
        parity["c" + str(j)] = 0
        parity["b" + str(j)] = e
        parity[j] = 1
    parity.update({"a": 0, "aux": e})
    spectator = [-1] if extra else []
    parity[-1] = 1
    interactions = [["b" + str(i), i, "c" + str(i + 1)] for i in range(h)]
    physical = [("b" + str(j), "c" + str(j)) for j in range(h + 1)]
    a = spectator + ["c0"]
    b = ["b" + str(h)]
    full = polygon(interactions + [a + b], range(h), physical, parity, h)
    # Evaluate Q0 A with the two-letter tree at the root.
    mapping = {"b0": (0, 0), "c0": (0, 1)}
    words = [[mapping.get(k, k) for k in row] for row in (interactions[0], a)]
    sign, qa = wick(words, [0], {mapping.get(k, k): p for k, p in parity.items()})
    result = polygon(
        interactions[1:] + [qa + ["a"], ["aux"] + b],
        [*range(1, h), 0],
        physical[1:] + [("a", "aux")],
        parity,
        h,
    )
    result *= sign * (-1) ** ((1 + extra) * e)
    assert full == result and abs(full) == 1, (h, extra, full, result)
    return full


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    for h in range(2, 8):
        a, b = test(h, False), test(h, True)
        assert a == -b
        print("H", h, "Q1(AB) = P1(Q0 A,B), even and odd A", a, b)
