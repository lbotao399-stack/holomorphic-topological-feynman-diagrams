"""Independent rational check of every monomial in the mixed cubature domain.

This imports only the proposed node-index/weight list.  It does not import
its orbit-moment construction, sparse solve, or finite-field integration.
The ten original triangle coordinates are stated explicitly below.
"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import factorial, prod
from pathlib import Path
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
SOURCE = ROOT / "explore/circuit-general/twistor-completion/mixed_orbit_cubature.py"
sys.path[:0] = [str(ROOT / "code"), str(SOURCE.parent)]
from mixed_orbit_cubature import mixed_rule


TRIANGLES = tuple(tuple(F(x, denominator) for x in row) for row, denominator in (
    ((1, 1, 5), 7), ((1, 3, 3), 7), ((1, 5, 1), 7),
    ((1, 1, 3), 5), ((1, 3, 1), 5), ((1, 1, 1), 3),
    ((3, 1, 3), 7), ((3, 3, 1), 7), ((3, 1, 1), 5),
    ((5, 1, 1), 7),
))


def check():
    dimensions = (2, 1, 1, 1, 1)
    original_indices = list(product(range(10), range(3), range(3), range(3), range(3)))
    rule = mixed_rule(dimensions, 9)
    weights = {original_indices[index]: weight for index, weight in rule["nodes"]}
    assert len(weights) == 378 and sum(weights.values()) == F(1, 2)
    assert all(sum(point) == 1 and min(point) > 0 for point in TRIANGLES)

    # Interval nodes in the centered coordinate are -sqrt(3/5), 0, sqrt(3/5).
    # Check sign pairing in the actual supplied node-index list, separately
    # in each of the four coordinates.  Every odd monomial then cancels
    # before any use of a moment equation.
    reflections = 0
    for point, weight in weights.items():
        for axis in range(1, 5):
            reflected = list(point)
            reflected[axis] = 2 - reflected[axis]
            assert weights.get(tuple(reflected), 0) == weight
            reflections += 1

    # Test all five possible positions of the triangle in the original
    # tensor product.  This is an exact permutation of the supplied list.
    permuted_rules = 0
    for position in range(5):
        dims = [1] * 5
        dims[position] = 2
        tensor = list(product(*(range(10 if d == 2 else 3) for d in dims)))
        actual = {}
        for index, weight in mixed_rule(tuple(dims), 9)["nodes"]:
            point = tensor[index]
            key = (point[position],) + point[:position] + point[position + 1:]
            actual[key] = weight
        assert actual == weights
        permuted_rules += 1

    # Sum the explicitly listed nodes at each independent triangle monomial
    # and each required noncentral interval support.  Even powers of every
    # noncentral centered interval node are exact rational powers of 3/5.
    sums = {}
    for a in range(5):
        for b in range(5 - a):
            for mask in range(16):
                sums[a, b, mask] = sum((weight * TRIANGLES[node[0]][0]**a
                    * TRIANGLES[node[0]][1]**b
                    for node, weight in weights.items()
                    if all(node[j + 1] != 1 for j in range(4) if mask >> j & 1)), F(0))

    total = even = odd = 0
    fingerprint = sha256()
    for a in range(5):
        for b in range(5 - a):
            for powers in product(range(5), repeat=4):
                if a + b + sum(powers) > 9:
                    continue
                total += 1
                if any(p & 1 for p in powers):
                    observed = expected = F(0)
                    odd += 1
                else:
                    mask = sum(1 << j for j, p in enumerate(powers) if p)
                    observed = sums[a, b, mask] * F(3, 5)**(sum(powers) // 2)
                    expected = F(factorial(a) * factorial(b), factorial(a + b + 2))
                    expected /= prod(p + 1 for p in powers)
                    assert observed == expected, (a, b, powers, observed, expected)
                    even += 1
                fingerprint.update((repr((a, b) + powers) + ":" + str(observed) + "\n").encode())

    # The centered-coordinate change is triangular and invertible in every
    # interval degree.  These are therefore all monomials in the original
    # polynomial space as well, not only a symmetric subspace of integrands.
    assert mixed_rule((2, 1, 1, 1, 1), 10) is None
    assert mixed_rule((2, 2, 1), 9) is None
    return {"pass": True, "arithmetic": "rational, with exact interval sign cancellation",
            "original_tensor_nodes": 810, "proposed_nodes": len(weights),
            "complete_monomials": total, "even_monomials": even,
            "odd_monomials_by_explicit_node_reflection": odd,
            "node_reflections": reflections, "triangle_positions": permuted_rules,
            "moment_sha256": fingerprint.hexdigest(),
            "source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
            "scope": "Every polynomial of total degree at most nine, triangle degree at most four, and each interval degree at most four."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = check()
    target = HERE / "2026-12-12-mixed-cubature-review.json"
    if args.write:
        target.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(target.read_text()) == result
    print(json.dumps(result, sort_keys=True))
