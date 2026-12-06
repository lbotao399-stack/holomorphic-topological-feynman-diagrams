"""Reintegrate original first-current numerators on a degree-19 grid at one prime."""

import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from math import prod

import numpy as np

from first_currents import FAMILY, FIBRES, PERIOD_TABLE
from weights import CHANNELS, EDGES, HERE, NewtonGrid, SeriesReduction, graph_for, orbit_codes
from core_sample import CoreSampler, fraction_rule
from htk import brute
from numerator import LowerSet

# A splitting prime separate from all primes used in coefficient reconstruction.
from sympy import prevprime


def residue(x, p):
    x = Fraction(x)
    return x.numerator * pow(x.denominator, -1, p) % p


def current_grid():
    # Fix the last conductance to one. The bare solve fixes the first.
    constraints = []
    for size, bound in ((3, 11), (4, 15)):
        for vertices in combinations(range(5), size):
            inside = tuple(e for e, (u, v) in enumerate(EDGES) if u in vertices and v in vertices)
            constraints.append((inside, bound))
            if size == 3:
                (outside,) = (
                    e for e, (u, v) in enumerate(EDGES) if u not in vertices and v not in vertices
                )
                constraints.append((inside + (outside,), 17))
    lower = LowerSet(
        9, 6, 19, constraints=[(tuple(e for e in edges if e != 9), b) for edges, b in constraints]
    )
    return NewtonGrid(lower), constraints


def tabulated(p):
    raw = json.loads(PERIOD_TABLE.read_bytes())["values"]
    codes = orbit_codes(np.asarray([row[0] for row in raw], dtype=np.int64), radix=16)
    order = np.argsort(codes)
    data = np.asarray(
        [[residue(raw[i][2].get(ch, 0), p) for ch in CHANNELS] for i in order], dtype=np.int64
    )
    if np.any(np.diff(codes[order]) <= 0):
        raise ArithmeticError("Duplicate high-level orbit")
    return codes[order], data


def direct_weights(grid, constraints, lengths, table, p):
    lower, (codes, values) = grid.lower, table
    moments = np.zeros((lower.M, 3), dtype=np.int64)
    nonzero = 0
    for start in range(0, lower.M, 32768):
        digits = lower.dig[start : start + 32768]
        beta = np.column_stack((digits, 19 - digits.sum(axis=1)))
        supported = (beta[:, -1] >= 0) & (beta[:, -1] <= 6)
        for edges, bound in constraints:
            supported &= beta[:, edges].sum(axis=1) <= bound
        powers = 6 - beta[supported] + lengths
        if len(powers):
            keys = orbit_codes(powers, radix=16)
            where = np.searchsorted(codes, keys)
            if np.any(where >= len(codes)) or not np.array_equal(codes[where], keys):
                raise ArithmeticError("A degree-19 scalar period is unavailable")
            moments[start : start + len(digits)][supported] = values[where]
            nonzero += len(powers)
    weights = []
    for column in moments.T:
        w = grid.weights(column, p)
        grid.check_moments(w, column, p)
        weights.append(w)
    return np.asarray(weights), nonzero


def minor3(matrix, rows, cols):
    i, j, k = rows
    u, v, w = cols
    return (
        matrix[i, u] * (matrix[j, v] * matrix[k, w] - matrix[j, w] * matrix[k, v])
        - matrix[i, v] * (matrix[j, u] * matrix[k, w] - matrix[j, w] * matrix[k, u])
        + matrix[i, w] * (matrix[j, u] * matrix[k, v] - matrix[j, v] * matrix[k, u])
    )


def original_currents(reduction, g, moments, p):
    """Grounded core potential in cofactors, including both oriented segments."""
    count = len(g)
    lap = np.zeros((4, 4, count), dtype=np.int64)
    sources = np.array([[residue(v, p) for v in row] for row in reduction.full_sources], dtype=np.int64)
    effective = sources[:5, :, None] * moments[:, 0] % p
    intervals = [i for i, c in enumerate(reduction.chains) if c.length == 2]
    for j, chain in enumerate(reduction.chains):
        u, v = chain.vertices[0], chain.vertices[-1]
        if u < 4:
            lap[u, u] += g[:, j]
        if v < 4:
            lap[v, v] += g[:, j]
        if u < 4 and v < 4:
            lap[u, v] -= g[:, j]
            lap[v, u] -= g[:, j]
        if j in intervals:
            x = moments[:, 1 + intervals.index(j)]
            s = sources[chain.vertices[1], :, None]
            effective[u] = (effective[u] + s * ((moments[:, 0] - x) % p) % p) % p
            effective[v] = (effective[v] + s * x % p) % p
    # Components of tau times the potentials; vertex 4 is grounded.
    potential = np.zeros((5, 2, count), dtype=np.int64)
    tau = np.zeros(count, dtype=np.int64)
    triples = [tuple(k for k in range(4) if k != i) for i in range(4)]
    for i in range(4):
        for j in range(4):
            cofactor = (-1) ** (i + j) * minor3(lap, triples[j], triples[i])
            potential[i] = (potential[i] + cofactor * effective[j]) % p
            if i == 0:
                tau += cofactor * lap[j, 0]
    if np.any(tau <= 0) or np.any(tau >= p):
        raise ArithmeticError("Positive Laplacian determinant outside the replay field")
    result = np.empty((13, 2, count), dtype=np.int64)
    for j, chain in enumerate(reduction.chains):
        u, v = chain.vertices[0], chain.vertices[-1]
        mean = g[:, j] * (potential[u] - potential[v]) % p
        if chain.length == 1:
            result[chain.edges[0]] = chain.signs[0] * mean % p
            continue
        x = moments[:, 1 + intervals.index(j)]
        s = sources[chain.vertices[1], :, None] * tau % p
        result[chain.edges[0]] = chain.signs[0] * (mean - s * ((moments[:, 0] - x) % p) % p) % p
        result[chain.edges[1]] = chain.signs[1] * (mean + s * x % p) % p
    return result


def rational_node(reduction, sampler, p):
    # Seven distinct interior nodes. Their weights integrate degrees 0,...,6
    # in the original (uncompressed) 12-by-12 density times each current.
    nodes = [Fraction(i, 8) for i in range(1, 8)]
    import sympy as sp

    weights = list(
        map(
            Fraction,
            sp.Matrix([[x**i for x in nodes] for i in range(7)]).inv()
            * sp.Matrix([Fraction(1, i + 1) for i in range(7)]),
        )
    )
    g = np.array([3, 5, 1, 4, 2, 6, 3, 7, 2, 1], dtype=np.int64)
    resistances = [Fraction(1, int(v)) for v in g]
    graph, C = reduction.G, reduction.G.cycle_matrix()
    direct = np.full((13, 2), Fraction(0), dtype=object)
    for choices in product(range(7), repeat=3):
        selected = iter(choices)
        fractions = []
        for chain in reduction.chains:
            if chain.length == 2:
                x = nodes[next(selected)]
                fractions.append((x, 1 - x))
            else:
                fractions.append((Fraction(1),))
        t = reduction.times(resistances, fractions)
        phi = brute.potentials(graph, t, reduction.full_sources)
        y = [[(phi[u][j] - phi[v][j]) / t[e] for j in range(2)] for e, (u, v) in enumerate(graph.edges)]
        U = brute.symanzik_U(graph, t, C)
        density = brute.density_T0_det(graph, t, y, C, e0=0)
        value = prod(weights[j] for j in choices) * density * U**9 * prod(int(z) ** 6 for z in g)
        direct += value * np.asarray(y, dtype=object)
    result = original_currents(reduction, g[None, :], sampler.samples(g[None, :], p), p)[:, :, 0]
    if not np.array_equal(result, [[residue(x, p) for x in row] for row in direct]):
        raise ArithmeticError("Uncompressed original cubature disagrees with the current numerator")
    return dict(conductances=g.tolist(), first_edge=[str(x) for x in direct[0]], original_minors=343)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--bivalent", action="store_true", help="Check the three-source covariant coefficients"
    )
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    p = 2000000000
    while True:
        p = int(prevprime(p))
        if fraction_rule(p):
            break
    grid, constraints = current_grid()
    table = tabulated(p)
    records = {}
    print(f"Independent grid: {grid.lower.M} points, p={p}", flush=True)
    for shape, (allocation, name) in FAMILY.items():
        fixture = json.loads((FIBRES / name).read_bytes())
        suffix = ".currents.json"
        sources = fixture["full_balanced_sources"]
        if args.bivalent:
            sources = json.loads((HERE / "checks.json").read_bytes())[shape]["bivalent_sources"]
            suffix = ".bivalent-currents.json"
        reduction = SeriesReduction(graph_for(allocation), sources)
        if tuple((c.vertices[0], c.vertices[-1]) for c in reduction.chains) != EDGES:
            raise ArithmeticError("Unexpected oriented core edge order")
        sampler = CoreSampler(reduction, fraction_moments=True, threads=args.threads)
        node = rational_node(reduction, sampler, p)
        weights, support = direct_weights(
            grid, constraints, np.array([c.length for c in reduction.chains]), table, p
        )
        result = np.zeros((13, 2, 3), dtype=np.int64)
        for start in range(0, grid.lower.M, 8192):
            digits = grid.lower.dig[start : start + 8192]
            g = np.ones((len(digits), 10), dtype=np.int64)
            g[:, :9] += digits
            currents = original_currents(reduction, g, sampler.samples(g, p), p)
            for h in range(3):
                products = currents * weights[h, start : start + len(digits)] % p
                result[:, :, h] = (result[:, :, h] + products.sum(axis=2)) % p
        exact = json.loads((HERE / (shape + suffix)).read_bytes())
        if p in exact["certificate"]["primes"]:
            raise ArithmeticError("Control prime was used in coefficient reconstruction")
        expected = [
            [[residue(component[ch], p) for ch in CHANNELS] for component in edge]
            for edge in exact["first_currents"]
        ]
        if not np.array_equal(result, expected):
            raise ArithmeticError(f"Integrated current differs for {shape}")
        records[shape] = dict(
            homogeneous_monomials=support,
            grid_points=grid.lower.M,
            prime=p,
            degree=19,
            gauge_edge=9,
            original_node=node,
            residues=result.tolist(),
        )
        if args.bivalent and shape == "triangle":
            from checks import enclosure

            # Edges 03,13,23 have vectors (1,-1),(-2,-1),(1,2) times one coefficient.
            # Swapping 3 and 4 reverses these, and the seven fixed edges vanish.
            coefficient = exact["first_currents"][4][0]
            multipliers = {4: (1, -1), 5: (-1, 1), 8: (-2, -1), 9: (2, 1), 10: (1, 2), 11: (-1, -2)}
            for e, edge in enumerate(exact["first_currents"]):
                for i, component in enumerate(edge):
                    factor = multipliers.get(e, (0, 0))[i]
                    if any(
                        Fraction(component[ch]) != factor * Fraction(coefficient[ch]) for ch in CHANNELS
                    ):
                        raise ArithmeticError("Triangle currents violate the source covariants")
            interval = enclosure(coefficient)
            if not interval[0] > 0 or coefficient["z5"] != "0":
                raise ArithmeticError(
                    "Expected a positive triangle coefficient with zero weight-five channel"
                )
            records[shape]["edge_03_coefficient_interval_over_10_to_22"] = interval
        print(f"{shape}: 78 independently integrated channel entries agree", flush=True)
    path = HERE / ("bivalent_current_controls.json" if args.bivalent else "first_current_controls.json")
    data = json.dumps(records, indent=2) + "\n"
    if args.write:
        path.write_text(data)
    elif path.read_text() != data:
        raise ArithmeticError("Direct insertion controls changed")


if __name__ == "__main__":
    main()
