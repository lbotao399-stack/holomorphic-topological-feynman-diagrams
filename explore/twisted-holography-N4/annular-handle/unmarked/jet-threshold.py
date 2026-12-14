"""Exact jet-cap, endpoint, and exterior tests for jet-threshold.md."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import factorial as fact, comb
from pathlib import Path
import json
from importlib.util import spec_from_file_location, module_from_spec

spec = spec_from_file_location(
    "ordered", Path(__file__).with_name("ordered-character.py")
)
oc = module_from_spec(spec)
spec.loader.exec_module(oc)


def cap(n, d):
    return max((d + n + 1) // 2, (d + 2 * n + 2) // 3)


def distributions(limit):
    tested = 0
    for n in range(1, limit + 1):
        for d in range(limit + 1):
            r = cap(n, d)
            for a in range(min(r, d) + 1):
                for b in range(min(r, d - a) + 1):
                    for c in range(min(r, d - a - b) + 1):
                        loads = [a, b, c]
                        capacities = [min(n, r - i) for i in loads]
                        # Fill degrees of three endpoints.  Missing degrees are
                        # precisely the wedge multiplicities on opposite pairs.
                        need = 2 * n
                        degrees = []
                        for capacity in capacities:
                            degrees.append(min(need, capacity))
                            need -= degrees[-1]
                        assert need == 0
                        wedges = [n - v for v in degrees]
                        assert sum(wedges) == n and min(wedges) >= 0
                        assert all(
                            loads[i] + sum(wedges) - wedges[i] <= r for i in range(3)
                        )
                        tested += 1
    return tested


def rising(j, k):
    return fact(j + k - 1) // fact(j - 1)


@cache
def moment(a, b, i, j):
    # Normalized integral of t^i(1-t)^j against t^(a-1)(1-t)^(b-1).
    return F(rising(a, i) * rising(b, j), rising(a + b, i + j))


def endpoints(n, limit):
    # Integrate the left endpoint by a triangular conditional-moment recursion.
    # The terminal odd parameter has marginal density (n+1)(1-t)^n.
    tail = [moment(1, n + 1, 0, k) for k in range(limit + 1)]
    left = [[F(1)] * (limit + 1) for _ in range(n + 1)]
    for j in range(n, 0, -1):
        if j < n:
            tail = [
                sum(
                    comb(k, l)
                    * moment(n - j + 1, 1, l, k - l)
                    * moment(2, j, 0, l)
                    * tail[l]
                    for l in range(k + 1)
                )
                for k in range(limit + 1)
            ]
        for k in range(limit + 1):
            value = tail[k]
            for i in range(1, j):
                value *= moment(n - i + 1, 1, k, 0)
            if j > 1:
                value *= moment(2, j - 1, k, 0)
            left[j - 1][k] = value
            if j == n:
                left[n][k] = moment(1, n + 1, k, 0)
            left[n][k] *= moment(n - j + 1, 1, k, 0) if j < n else 1
    for k in range(limit + 1):
        # Right endpoint directly as a product of interval and triangle moments.
        for j in range(1, n + 2):
            if j == n + 1:
                right = moment(n, 2, 0, k)
            else:
                right = moment(n, 2, k, 0)
                if j > 1:
                    right *= moment(2, j - 1, k, 0)
                for i in range(j, n):
                    right *= moment(2, i, 0, k)
            formula = F(
                rising(j, k) * rising(2, k), rising(n + 1, k) * rising(n + 2, k)
            )
            assert right == formula == left[n + 1 - j][k]
    totals = [sum(columns[k] for columns in left) for k in range(limit + 1)]
    for d in range(limit + 1):
        averaged = sum(comb(d, k) * (-1) ** k * totals[k] for k in range(d + 1))
        assert averaged == F(n * (n + 1), d + n)
        measured = averaged * oc.density(n) * fact(n) ** 2 * fact(n + d) / fact(d)
        assert measured == comb(d + n - 1, d)
    return (n + 1) * (limit + 1)


def color(n):
    # Each placement of the distinguished scalar and both ghost orientations.
    a = {(0, 0): -2, (1, 1): 1, (2, 2): 1}
    s, u, v = {(1, 2): 1}, {(0, 1): 1}, {(2, 0): 1}
    for j in range(n + 1):
        profile = [a] * j + [s] + [a] * (n - j)
        for reverse in (0, 1):
            left, right = (v, u) if reverse else (u, v)
            for field in reversed(profile):
                right = oc.comm(field, right)
            assert (-1) ** ((n + 1) * reverse) * oc.trace(left, right) == 3**n


def exterior(n, d):
    # Each shared affine odd letter at t=0 contributes alpha. At t=1
    # every derivative selects a beta in some slot, survivors need all betas.
    a = n + d
    r = cap(n, d)
    # Partition shared factors by choosing which incident arrow provides
    # the derivative. Load of S is the number left from both sets.
    best = min(max(x, y, a + n - x - y) for x in range(a + 1) for y in range(n + 1))
    assert best == r
    assert 2 * (r - 1) < a or 3 * (r - 1) < a + n
    return 1


def raw_low(n, d):
    # Expand the actual polynomial shift for the marked position
    # against the two endpoint moment vectors. Compare permutations.
    m = n + 1
    # Degree d in each parameter. Use interpolation on 0,...,d.
    poly = []
    for i in range(d + 1):
        row = [F(1)]
        for j in range(d + 1):
            if j != i:
                v = [F(0)] * (len(row) + 1)
                for k, a in enumerate(row):
                    v[k] -= a * j / (i - j)
                    v[k + 1] += a / (i - j)
                row = v
        poly.append(row)

    def simplex(i, j):
        return F(fact(i) * fact(j + n - 1), fact(i + j + n + 1))

    line = [sum(x / (k + 2) for k, x in enumerate(row)) for row in poly]
    tri = {
        (a, b): sum(
            x * y * simplex(i, j)
            for i, x in enumerate(poly[a])
            for j, y in enumerate(poly[b])
        )
        for a, b in product(range(d + 1), repeat=2)
    }
    totals = [F(0), F(0)]
    for point in product(range(d + 1), repeat=2 * n):
        weight = tri[point[-2:]]
        if n == 2:
            weight *= line[point[0]] * line[point[1]]
        for side, coords in enumerate(oc.barycentric(n, point)):
            for path in permutations(range(m)):
                totals[side] += weight * (1 - coords[path.index(0)]) ** d
    measured = [x * fact(n + d) * fact(n) / fact(d) for x in totals]
    assert measured == [comb(d + n - 1, d)] * 2
    return measured[0]


def main():
    limit = 24
    placements = 0
    moment_count = 0
    for n in range(1, limit + 1):
        color(n)
        moment_count += endpoints(n, limit)
        placements += 2 * (n + 1)
    results = {
        "n_max": limit,
        "D_max": limit,
        "capacity_tests": distributions(limit),
        "oriented_color_tests": placements,
        "paired_endpoint_moments": moment_count,
        "minimal_exterior_loads": sum(
            exterior(n, d) for n in range(1, limit + 1) for d in range(limit + 1)
        ),
        "raw_shift_responses": [[int(raw_low(n, d)) for d in range(8)] for n in [1, 2]],
        "least_local_jet_order": [[cap(n, d) for d in range(9)] for n in range(1, 9)],
    }
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
