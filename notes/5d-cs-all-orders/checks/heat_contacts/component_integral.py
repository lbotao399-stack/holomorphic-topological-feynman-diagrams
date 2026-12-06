"""Independent component integral with three external ghosts and one top form.

Choose the incident half-edges at each vertex first. Contract the component
variables by successive left derivatives. The Gaussian uses the original
grounded Laplacian; neither path currents nor projective minors enter.
"""

from collections import Counter
from itertools import product
from math import prod

import sympy as sp


def parity(letters):
    return sum(x > y for i, x in enumerate(letters) for y in letters[i + 1 :]) % 2


def assignments(incident, anchor):
    """For one spatial direction, the top-form vertex already supplies it."""
    rows = [slots for vertex, slots in enumerate(incident) if vertex != anchor]
    return [
        row for row in product(*rows) if len({slot // 2 for slot in row}) == len(row)
    ]


def coefficient_sign(masks, vertex_words, edges):
    sign = 0
    remaining = []
    for word in vertex_words:
        letters = []
        for position, h in enumerate(word):
            if len(masks[h]) % 2 == 0:
                letters.append(position)
                remaining.append(h)
            letters.extend(3 + i for i in masks[h])
        sign += parity(letters)
    # Only odd coefficient variables acquire a sign under a left derivative.
    for h in range(2 * len(edges)):
        if h in remaining:
            sign += remaining.index(h)
            remaining.remove(h)
    for e in range(len(edges)):
        left, right = masks[2 * e : 2 * e + 2]
        # Read dx_tail^S dx_head^T in the ordered product of differences.
        sign += len(right) + parity(left + right)
        # Read the coefficient of A_tail A_head with coefficients on the left.
        sign += len(left) * (1 + len(right))
    return (-1) ** sign


def collect(edges, external):
    incident = [[] for _ in range(1 + max(map(max, edges)))]
    for e, (tail, head) in enumerate(edges):
        incident[tail].append(2 * e)
        incident[head].append(2 * e + 1)
    first = 2 * len(edges)
    vertices = [
        [first + j for j, v in enumerate(external) if v == vertex] + slots
        for vertex, slots in enumerate(incident)
    ]
    options = assignments(incident, external[-1])
    count = Counter()
    for forms in product(options, repeat=3):
        masks = [[] for _ in range(first + 4)]
        masks[-1] = [0, 1, 2]
        for i, chosen in enumerate(forms):
            for slot in chosen:
                masks[slot].append(i)
        missing = [
            tuple(i for i in range(3) if i not in masks[2 * e] + masks[2 * e + 1])
            for e in range(len(edges))
        ]
        if any(len(m) > 1 for m in missing) or missing.count(()) != 1:
            continue
        by_type = tuple(
            tuple(e for e, m in enumerate(missing) if m == (i,)) for i in range(3)
        )
        interior = sum(i * len(es) for i, es in enumerate(by_type))
        count[missing.index(()), by_type] += (-1) ** interior * coefficient_sign(
            masks, vertices, edges
        )
    return count


def evaluate(edges, external, times, sources):
    rows = collect(edges, external)
    m = max(map(max, edges))
    incidence = sp.Matrix(
        [[int(v == i) - int(v == j) for v in range(m)] for i, j in edges]
    )
    conductance = sp.diag(*(1 / sp.Integer(t) for t in times))
    laplacian = incidence.T * conductance * incidence
    transfer = conductance * incidence * laplacian.inv()
    means = 4 * transfer * sp.Matrix(sources)
    covariance = transfer * incidence.T * conductance / 2
    result = [0] * len(edges)
    for (mark, (real, z1, z2)), coefficient in rows.items():
        moment = covariance[real] if real else 1
        result[mark] += (
            coefficient
            * moment
            * prod(means[e, 0] for e in z1)
            * prod(means[e, 1] for e in z2)
        )
    return result, prod(times) * laplacian.det()


def audit():
    tree, _ = evaluate([(0, 1)], [0, 0, 1, 1], [1], [[0, 0]])
    if tree != [-1]:
        raise ArithmeticError("The ordered heat bracket failed its unit-volume test.")
    sources = [(3, -1), (1, 0), (0, 1), (-2, 1), (1, -2)]
    product_of_brackets = sp.Matrix(sources[1:3]).det() * sp.Matrix(sources[3:5]).det()
    times = [2, 5, 3, 7, 13, 11, 17]
    result = {"tree": int(tree[0])}
    for shape, paths, orientation in [
        ("133", [[0, 5], [0, 1, 2, 5], [0, 3, 4, 5]], 1),
        ("223", [[0, 1, 5], [0, 2, 5], [0, 3, 4, 5]], -1),
    ]:
        edges = [edge for path in paths for edge in zip(path, path[1:])]
        components, kirchhoff = evaluate(edges, [1, 2, 3, 4], times, sources)
        # The signed color word W is minus the local color product for either
        # theta. The tree has the positive local word. The remaining common
        # component sign is measured at the tree above.
        ratios = [
            c * kirchhoff / (-orientation * 128 * t * product_of_brackets)
            for c, t in zip(components, times)
        ]
        if ratios != tree * len(times):
            raise ArithmeticError(
                f"Component integral disagrees with tree bracket for {shape}."
            )
        result[shape] = {
            "kirchhoff": int(kirchhoff),
            "direct_components": list(map(str, components)),
            "ratios_to_signed_words": list(map(int, ratios)),
        }
    return result


if __name__ == "__main__":
    print(audit())
