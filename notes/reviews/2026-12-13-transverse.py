"""Independent four-vector tree and box replay by interior simplex cubature."""

from fractions import Fraction
from itertools import permutations, product
import json
from math import factorial, prod
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "explore/physics/anomalies/ks-exchange/transverse.json"
MOMENTA = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, -1, -1]], dtype=np.int64)
BASIS = np.eye(3, dtype=np.int64)
EPSILON = np.array([[np.cross(a, b) for b in BASIS] for a in BASIS])
LABELS = tuple(permutations(range(4)))


def cubature():
    """For polynomials homogeneous of degree four, return integer-scaled nodes and weights."""
    weights = {(0, 0, 0, 4): 79, (0, 0, 1, 3): -68, (0, 0, 2, 2): 142,
               (0, 1, 1, 2): -12, (1, 1, 1, 1): 2}
    grid = [t for t in product(range(5), repeat=4) if sum(t) == 4]
    nodes = [tuple(a+1 for a in t) for t in grid]
    values = [Fraction(weights[tuple(sorted(t))], 860160) for t in grid]
    for powers in grid:
        result = sum(w*prod(x**m for x, m in zip(node, powers))
                     for node, w in zip(nodes, values))
        assert result == Fraction(prod(map(factorial, powers)), 840)
    return np.array(nodes, dtype=np.int64), values


def determinant(a, b, c):
    return int(a @ np.cross(b, c))


def trees(u):
    """Evaluate every labelled sphere tree before dividing by eight symmetries."""
    def vertex(i, j, z):
        ordinary = determinant(u[i], u[j], z)
        corrected = (u[i] @ MOMENTA[j]) * (u[j] @ (-MOMENTA[i]-MOMENTA[j])) * (z @ MOMENTA[i])
        return ordinary, int(corrected)

    totals = [0, 0, 0]
    for order in LABELS:
        i, j, k, l = order
        sign = (-1)**sum(a > v for n, a in enumerate(order) for v in order[n+1:])
        for a, b in product(BASIS, repeat=2):
            edge = determinant(a, b, MOMENTA[i]+MOMENTA[j])
            if not edge:
                continue
            left, right = vertex(i, j, a), vertex(k, l, b)
            for r, s in product(range(2), repeat=2):
                totals[r+s] += sign * edge * left[r] * right[s]
    return [Fraction(v, 8) for v in totals]


def boxes(u, nodes, weights):
    """Contract vertex and propagator epsilon tensors separately at each interior node."""
    values = np.zeros((2, len(nodes)), dtype=np.int64)
    for order in LABELS:
        v = u[list(order)]
        partial = MOMENTA[list(order)].cumsum(0)
        currents = 8 * partial[None, :, :] - (nodes @ partial)[:, None, :]
        assert abs(currents).max() <= 16
        # Each disk contributes a minus, so their product is positive.
        sums = np.roll(currents, 1, axis=1) + currents
        values[0] += (v*sums).sum(2).prod(1)
        closed = np.eye(3, dtype=np.int64)
        for i in range(4):
            sphere = np.einsum("abc,a->bc", EPSILON, v[i])
            edge = np.einsum("def,kf->kde", EPSILON, currents[:, i])
            closed = closed @ sphere @ edge
        values[1] += np.trace(closed, axis1=1, axis2=2)
    # Divide by the box automorphism order and by 3! in the scalar kernel.
    return [sum(int(x)*w for x, w in zip(row, weights))/48 for row in values]


def run():
    nodes, weights = cubature()
    data = json.loads(INPUT.read_text())
    assert data["momenta"] == MOMENTA.tolist()
    choices = [[BASIS[1], BASIS[2]], [BASIS[0], BASIS[2]], [BASIS[0], BASIS[1]],
               [BASIS[0]-BASIS[1], BASIS[1]-BASIS[2]]]
    # At most eight internal sums in a closed box, at most six terms per disk.
    assert 24 * 3**8 * (6*16)**4 < 2**62
    for record, vectors in zip(data["gravity"], product(*choices), strict=True):
        u = np.array(vectors)
        assert u.tolist() == record["vectors"]
        assert not (MOMENTA*u).sum(1).any()
        gauge, sphere = boxes(u, nodes, weights)
        ss, st, tt = trees(u)
        assert [ss, st, tt] == [record[s] for s in ("tree_ss", "tree_st", "tree_tt")]
        assert gauge == Fraction(record["gauge_box"]) and sphere == Fraction(record["sphere_box"])
        assert ss == st == 0 and 28*gauge + 16*sphere + 2*tt == 0
    print("35 quartic moments, 16 transverse assignments, all entries agree.")


if __name__ == "__main__":
    run()
