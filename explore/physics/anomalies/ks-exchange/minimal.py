"""Exact local identities with scalar spectators and an off-shell quantum primitive."""

from fractions import Fraction as F
from itertools import combinations, product, permutations
from math import factorial, prod
from pathlib import Path
from argparse import ArgumentParser
import json

import numpy as np

from transverse import P, sign, dot, cross, det, scale, add, disk, quadrature


def splits(n, slots):
    """Distinct, labelled scalar waves. Keep their input momenta as independent symbols."""
    groups = np.array(list(product(range(slots), repeat=n)), dtype=np.int64).reshape((slots**n, n))
    masks = [(groups == i).astype(np.int64) for i in range(slots)]
    momenta = [np.pad(m, ((0, 0), (3, 0))) for m in masks]
    sizes = [m.sum(axis=1) for m in masks]
    return momenta, sizes


def wedge(a, b, c):
    """All three-minor coefficients in a free basis of incoming waves."""
    i, j, k = np.array(list(combinations(range(a.shape[1]), 3))).T
    return (
        a[:, i] * (b[:, j] * c[:, k] - b[:, k] * c[:, j])
        + a[:, j] * (b[:, k] * c[:, i] - b[:, i] * c[:, k])
        + a[:, k] * (b[:, i] * c[:, j] - b[:, j] * c[:, i])
    )


def outer(a, b):
    return a[..., None] * b[..., None, :]


def classical(n):
    # H=1/2. The common powers of rho cancel and are stripped off.
    assert n <= 6
    z = np.array([prod(range(1, 2 * i + 1, 2)) for i in range(n + 2)], dtype=np.int64)
    fact = np.array([factorial(i) for i in range(n + 2)], dtype=np.int64)
    assert 4**n * max(int(z[-1]), int(fact[-1])) * 2 ** (n + 1) * 6**4 < 2**62
    basis = np.eye(3 + n, dtype=np.int64)
    k, l, p = basis[:3]
    q = -basis.sum(axis=0)
    waves = [k, l, p, q]
    (left, right), (x, y) = splits(n, 2)
    # One vector. The gauge vertex has y scalar spectators, the disk x.
    one = z[n + 1] * k
    one += (fact[x] * z[y] * 2**x) @ (-k - left - 2 * p - k - left - 2 * q - k - left - 2 * l)
    assert not one.any()
    # Two vectors. Each entry is a coefficient of u(momentum i) v(momentum j).
    opened = -outer(k + left + 2 * p, l + right + 2 * q) + outer(
        k + left + 2 * q, l + right + 2 * p
    )
    flow = k + l + left
    sphere = outer(q - p, flow) - outer(flow, q - p)
    variation = outer(k, q - p) - outer(q - p, l)
    two = 2 * fact[n + 1] * variation + np.einsum(
        "i,ijk->jk", fact[x] * fact[y], opened + 2 * sphere
    )
    assert not two.any()
    # Four vectors. Each entry is a coefficient of one component of one momentum.
    for labels in product(P[:3], repeat=4):
        four = sum(
            fact[n + 1]
            * (-1) ** i
            * det(*(labels[j] for j in range(4) if j != i))
            * np.outer(waves[i], labels[i])
            for i in range(4)
        )
        for j in (1, 2, 3):
            a, b = sorted({1, 2, 3} - {j})
            f = (fact[x] * fact[y]) @ (k + waves[j] + left)
            c = cross(cross(labels[0], labels[j]), cross(labels[a], labels[b]))
            four += sign((0, j, a, b)) * np.outer(f, c)
        assert not four.any()
    # Four gauge labels. Compare the full scalar dependence of the tree and box.
    tree = 0
    for j in (1, 2, 3):
        a, b = sorted({1, 2, 3} - {j})
        tree += (
            sign((0, j, a, b))
            * (fact[x] * fact[y])
            @ wedge((waves[j] - k)[None, :], (waves[b] - waves[a])[None, :], k + waves[j] + left)
        )
    sums, sizes = splits(n, 4)
    weights = prod(z[count] for count in sizes)
    box = weights @ wedge(*(waves[i] + sums[i] for i in range(3)))
    shift = basis[3:].sum(axis=0)
    expected = wedge(*[(4 * r + shift)[None, :] for r in (k, l, p)])[0]
    assert np.array_equal(64 * box, 2**n * fact[n + 1] * expected)
    assert not (12 * box + 2**n * tree).any()
    return dict(
        scalars=n,
        tree_distributions=2**n,
        box_distributions=4**n,
        vector_coefficients=n + 3,
        mixed_coefficients=(n + 3) ** 2,
        sphere_coefficients=81 * 3 * (n + 3),
        gauge_coefficients=len(tree),
        nonzero_box_coefficients=int(np.count_nonzero(box)),
    )


def quantum():
    # General k,l,p independent. Both incoming divergences are retained.
    data = []
    k, l, p, q = P
    ix, weights, den = quadrature(2)
    for u, v in product(P[:3], repeat=2):
        val = 0
        for order in permutations(range(4)):
            # The transverse simplification in disk() omits minus the divergence.
            a, b = (
                np.asarray(disk(order, order.index(i), (u, v)))[ix[i]] - dot(w, P[i])
                for i, w in enumerate((u, v))
            )
            val += int(weights @ (a * b))
        box = F(val, den * 48)
        r = scale(-1, add(k, l))
        first = scale(dot(u, l) * dot(v, r), k)
        second = scale(-dot(u, r) * dot(v, k), l)
        end = add(q, scale(-1, p))
        sphere = -F(det(add(first, second), end, add(k, l)), 24)
        shift = -F(dot(u, k) * dot(v, k) * det(k, l, p) - dot(v, l) * dot(u, l) * det(l, k, p), 12)
        assert box == -F(dot(u, l) * dot(v, k), 6)
        assert box + sphere + shift == 0
        data.append(
            dict(vectors=[u, v], box=str(box), sphere=str(sphere), linear_differential=str(shift))
        )
    assert sum(row["linear_differential"] != "0" for row in data) == 2
    return data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = dict(leading=[classical(n) for n in range(7)], off_shell_mixed=quantum())
    path = Path(__file__).with_suffix(".json")
    text = json.dumps(data, indent=2) + "\n"
    if args.write:
        path.write_text(text)
    elif text != path.read_text():
        raise ArithmeticError("The moving-scalar identities changed.")
    print(
        "Leading spectator counts",
        len(data["leading"]),
        "off-shell mixed coefficients",
        len(data["off_shell_mixed"]),
    )
