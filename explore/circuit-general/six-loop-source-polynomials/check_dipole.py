"""Replay the dipole current distribution on the three six-loop K5 subdivisions."""

import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from math import comb
import sys

import numpy as np

from source_polynomial import evaluate
from weights import CHANNELS, FIBRES, FIXTURES, HERE, SeriesReduction, graph_for, monomial_orbits, table_data
from core_numerator import primes_for
from core_sample import CoreSampler
from reciprocal import integer_certificate, reciprocal_plan
from htk import brute
from htk.linalg import det

sys.path.insert(0, str(HERE.parent / "k5-boundary"))
from guarded import E5, channels, dim, k5_bridge


def moment_factor(first, second, order):
    """Moment of r**order with density r**(first-1) (1-r)**(second-1)/B."""
    return Fraction(comb(first + order - 1, order), comb(first + second + order - 1, order))


def edge_rescaling(graph, sources, edge):
    times = [Fraction(i + 2, i + 1) for i in range(graph.ne)]
    currents = brute.currents(graph, times, sources)
    density = brute.density(graph, times, sources).rational()
    if not density:
        raise ArithmeticError("The original determinant vanishes on the dipole control.")
    direct = currents[edge][0]
    for scale in (Fraction(2, 3), Fraction(1), Fraction(7, 2)):
        changed = times.copy()
        changed[edge] /= scale
        new_currents = brute.currents(graph, changed, sources)
        divisor = 1 + (scale - 1) * direct
        for f, row in enumerate(currents):
            for j, value in enumerate(row):
                predicted = value + (int(f == edge) - row[0]) * (scale - 1) * currents[edge][j] / divisor
                if new_currents[f][j] != predicted:
                    raise ArithmeticError("Conductance change disagrees with the grounded currents.")
        new_density = brute.density(graph, changed, sources).rational()
        h = len(sources[0])
        if new_density / scale != density * scale**h / divisor**(graph.loops + h):
            raise ArithmeticError("Wrong Jacobian for the oriented current volume.")
    return dict(times=list(map(str, times)), density=str(density), direct_current=str(direct))


def integrate_edge_first(graph, sources, edge, table, threads):
    """Retain every numerator monomial, group by the time power, then apply the beta integral."""
    reduction = SeriesReduction(graph, sources)
    proof = integer_certificate(reduction)
    plan = reciprocal_plan(reduction)
    codes, scalings, table_values = table
    support, orbits, _ = monomial_orbits(plan, codes)
    chain = next(c for c, row in enumerate(reduction.chains) if edge in row.edges)
    if reduction.chains[chain].length != 1:
        raise ArithmeticError("This check requires an unsplit core edge.")
    powers = plan.period_powers(plan.exponents()[support])
    edge_powers = powers[:, chain]
    denominator = proof["denominator"]
    heights = [proof["coefficient_bound"] * sum(map(abs, table_values[orbits, j]))
               for j in range(len(CHANNELS))]
    sampler = CoreSampler(reduction, threads=threads)
    points = plan.sample_points()
    integers = [[0] * len(CHANNELS) for _ in range(8)]
    used, modulus = [], 1
    nonzero = np.zeros(len(orbits), dtype=bool)
    for p in primes_for(reduction):
        if p <= plan.grid_laplacian_bound or denominator % p == 0 or not sampler.accepts_prime(p):
            continue
        samples = sampler.samples(points, p)
        expanded = plan.lower_set.newton_to_monomial(samples, p)
        if np.any(expanded[~support]):
            raise ArithmeticError("The original numerator exceeds the graph-rank support.")
        coeff = expanded[support] * (denominator % p) % p
        nonzero |= coeff != 0
        for j in range(len(scalings)):
            period = (table_values[:, j] % p).astype(np.int64)[orbits]
            residues = np.zeros(8, dtype=np.int64)
            np.add.at(residues, edge_powers, (coeff * period) % p)
            for power in range(1, 8):
                current = integers[power][j]
                residue = int(residues[power]) % p
                integers[power][j] += modulus * ((residue - current) * pow(modulus, -1, p) % p)
        modulus *= p
        used.append(p)
        if modulus > 2 * max(heights + [proof["coefficient_bound"]]):
            break
    else:
        raise ArithmeticError("The reconstruction modulus is insufficient.")
    groups = {}
    for power in range(1, 8):
        row = [x if 2*x <= modulus else x-modulus for x in integers[power]]
        if any(abs(x) > bound for x, bound in zip(row, heights)):
            raise ArithmeticError("Integrated monomial group exceeds its height bound.")
        if any(row):
            groups[power] = [Fraction(x, denominator*scale) for x, scale in zip(row, scalings)]
    support_counts = {int(a): int(np.count_nonzero(nonzero & (edge_powers == a)))
                      for a in np.unique(edge_powers[nonzero])}
    if set(support_counts) != {6} or set(groups) != {6}:
        raise ArithmeticError("A nonzero original term has an unexpected dipole edge power.")
    moments = {}
    for order in (0, 1, 2, 3, 12, 100):
        moments[order] = [sum(row[j] * moment_factor(8 - a, a, order) for a, row in groups.items())
                          for j in range(len(CHANNELS))]
    return moments, dict(edge_power_counts=support_counts, supported=len(orbits),
                         primes=used, modulus=str(modulus), channel_bounds=list(map(str, heights)))


def two_insertions():
    """Expand both original leverage numerators and integrate all 2,500 level-ten terms."""
    parent = (6, 4, 5, 5, 5, 4, 5, 5, 4, 5)
    if not dim.momentum_convergent(parent, 8) or parent[0] != 6:
        raise ArithmeticError("Invalid scalar control.")
    trees = []
    for tree in combinations(range(len(E5)), 4):
        if 0 not in tree:
            continue
        components = [{i} for i in range(5)]
        for e in tree:
            u, v = E5[e]
            left, right = next(s for s in components if u in s), next(s for s in components if v in s)
            if left is not right:
                left.update(right)
                components.remove(right)
        if len(components) == 1:
            trees.append(tuple(int(i not in tree) for i in range(10)))
    if len(trees) != 50:
        raise ArithmeticError("A K5 edge belongs to 50 spanning trees.")
    multiplicities = {}
    for left, right in product(trees, repeat=2):
        powers = tuple(a+b+c for a, b, c in zip(parent, left, right))
        key = k5_bridge.signature_key(powers)
        multiplicities[key] = multiplicities.get(key, 0) + 1
    total = [Fraction(0)] * 3
    for powers, count in multiplicities.items():
        for lower, coefficient in dim.lower_momentum(powers, 10):
            value = channels(k5_bridge.k5_period(E5, lower, 9))
            for j, v in enumerate(value):
                total[j] += count * coefficient * v
    bare = channels(k5_bridge.k5_period(E5, parent, 8))
    if tuple(total) != tuple(v * moment_factor(2, 6, 2) for v in bare):
        raise ArithmeticError("The explicit level-ten double insertion disagrees with the beta integral.")
    return dict(parent=parent, labeled_terms=len(trees)**2, level_ten_orbits=len(multiplicities),
                channels=list(map(str, total)))


def row(value):
    return [Fraction(value[key]) for key in CHANNELS]


def calculation(threads):
    table = table_data()
    previous = json.loads((HERE / "checks.json").read_text())
    triangle = json.loads((HERE / "triangle_response.json").read_text())["samples"][0]
    cases, dipoles = {}, []
    for (shape, allocation, filename), edge in zip(FIXTURES, (2, 4, 2)):
        graph = graph_for(allocation)
        u, v = graph.edges[edge]
        fixed = json.loads((FIBRES / filename).read_text())["full_balanced_sources"]
        sources = [[int(i == u) - int(i == v), fixed[i][1]] for i in range(graph.nv)]
        point = edge_rescaling(graph, sources, edge)
        moments, proof = integrate_edge_first(graph, sources, edge, table, threads)
        bare = evaluate(shape, sources, threads)
        dipole = row(bare["channels"])
        for order, values in moments.items():
            if values != [moment_factor(2, 6, order)*v for v in dipole]:
                raise ArithmeticError(f"Independent dipole integral differs at order {order}.")
        old = previous[shape]
        third = triangle["value"] if shape == "triangle" else old["bivalent"]
        minor = det([dipole, row(old["reference"]["channels"]), row(third["channels"])])
        if not minor:
            raise ArithmeticError("Singular three-source span on " + shape)
        cases[shape] = dict(edge=edge, sources=sources, bare=bare, rational_point=point,
                            moments={k:list(map(str, v)) for k, v in moments.items()},
                            edge_integration=proof, bare_span_minor=str(minor))
        dipoles.append(dipole)
        print(shape, "edge", edge, "nonzero monomials", proof["edge_power_counts"],
              "second moment", cases[shape]["moments"][2], flush=True)
    minor = det(dipoles)
    if not minor:
        raise ArithmeticError("The three dipole periods do not recover the three constants.")
    double = two_insertions()
    print("Double insertion:", double["labeled_terms"], "terms,", double["level_ten_orbits"],
          "level-ten orbits. Three-dipole determinant:", minor, flush=True)
    return dict(cases=cases, dipole_minor=str(minor), two_insertions=double)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = json.dumps(calculation(args.threads), indent=2) + "\n"
    path = HERE / "dipole_checks.json"
    if args.write:
        path.write_text(record)
    elif path.read_text() != record:
        raise ArithmeticError("The six-loop dipole certificate differs.")
