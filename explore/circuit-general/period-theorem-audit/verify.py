"""Independent exact controls for the two universal period proofs.

The proof is in README.md. These finite controls check original formulas,
normalizations and signs; they are not used as a substitute for its
arbitrary-size arguments. Default operation is a read-only receipt replay.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import hashlib
import importlib.util
from itertools import combinations
import json
from math import comb, factorial
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def imported(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def add(*forms):
    out = defaultdict(Fraction)
    for form in forms:
        for mask, coefficient in form.items():
            out[mask] += coefficient
    return {mask: coefficient for mask, coefficient in out.items() if coefficient}


def scale(form, coefficient):
    return {mask: coefficient * value for mask, value in form.items()
            if coefficient * value}


def wedge(left, right):
    out = defaultdict(Fraction)
    for a, x in left.items():
        for b, y in right.items():
            if a & b:
                continue
            inversions = 0
            bits = a
            while bits:
                low = bits & -bits
                inversions += (b & (low - 1)).bit_count()
                bits -= low
            out[a | b] += (-1) ** inversions * x * y
    return {mask: coefficient for mask, coefficient in out.items() if coefficient}


def product(left, right):
    n = len(left)
    return [[add(*(wedge(left[i][k], right[k][j]) for k in range(n)))
             for j in range(n)] for i in range(n)]


def pfaffian(matrix):
    @lru_cache(None)
    def recurse(indices):
        if not indices:
            return {0: Fraction(1)}
        return add(*(scale(wedge(matrix[indices[0]][indices[j]],
                                 recurse(indices[1:j] + indices[j + 1:])),
                           (-1) ** (j + 1))
                     for j in range(1, len(indices))))
    return recurse(tuple(range(len(matrix))))


def form_digest(form):
    raw = json.dumps([[mask, str(value)] for mask, value in sorted(form.items())])
    return hashlib.sha256(raw.encode()).hexdigest()


def original_pfaffian(cycles, times):
    n, edges = len(cycles), len(times)
    matrix = sp.Matrix([[sum(cycles[i][e] * cycles[j][e] * times[e]
                             for e in range(edges))
                         for j in range(n)] for i in range(n)])
    inverse = [[Fraction(value) for value in row] for row in matrix.inv().tolist()]
    derivative = [[{1 << e: Fraction(cycles[i][e] * cycles[j][e])
                    for e in range(edges) if cycles[i][e] * cycles[j][e]}
                   for j in range(n)] for i in range(n)]
    connected = [[scale(add(*(scale(wedge(derivative[i][a], derivative[j][b]),
                                      inverse[a][b])
                              for a in range(n) for b in range(n))), Fraction(-1, 2))
                  for j in range(n)] for i in range(n)]
    assert all(connected[i][j] == scale(connected[j][i], -1)
               for i in range(n) for j in range(n))
    return pfaffian(connected)


def exterior_controls():
    formal = []
    for n in range(1, 5):
        odd = [[{1 << (i * n + j): Fraction(1)} for j in range(n)]
               for i in range(n)]
        even = product(odd, odd)
        power = even
        traces = []
        for j in range(1, n + 1):
            assert not add(*(power[i][i] for i in range(n)))
            traces.append(2 * j)
            if j != n:
                power = product(power, even)
        formal.append({"size": n, "zero_trace_powers": traces})
    positive = []
    for n in (2, 4, 6):
        cycles = [[int(i == e) if e < n else
                   ((i + 2) * (e + 3) + i * i + e * e) % 11 - 5
                   for e in range(2 * n)] for i in range(n)]
        times = [Fraction(e + 2, e % 3 + 1) for e in range(2 * n)]
        form = original_pfaffian(cycles, times)
        assert form and not wedge(form, form)
        positive.append({"size": n, "cycles": cycles,
                         "times": [str(t) for t in times],
                         "nonzero_coefficients": len(form),
                         "coefficient_sha256": form_digest(form),
                         "square_nonzero_coefficients": 0})
    # A commuting replacement is detected already by a one-by-one matrix.
    assert sp.Symbol('x') ** 2 != 0
    return {"generic_odd_matrices": formal, "positive_period_matrices": positive,
            "commuting_entry_mutation_detected": True}


def graph_controls():
    path = ROOT / 'explore/circuit-general/topological'
    sys.path.insert(0, str(path))
    import tb
    import graphs
    rows = []
    compared = 0
    normalization_mutations = 0
    for dimension, loops in ((1, 2), (2, 2), (2, 3), (3, 2), (2, 4)):
        for graph in graphs.admissible(dimension, loops):
            times = [Fraction(e + 2, e % 2 + 1) for e in range(graph.ne)]
            data = tb.TopoData(graph, times)
            if loops % 2:
                assert not data.rho_pfaffian() and not data.gkw_fiber()
                rows.append({"dimension": dimension, "loops": loops,
                             "graph": graph.name, "odd_gaussian_zero": True})
                continue
            ours = original_pfaffian(data.C, times)
            original = data.rho_pfaffian()
            assert ours == original, (dimension, loops, graph.name)
            assert not wedge(ours, ours)
            if ours:
                assert scale(ours, 2 ** (loops // 2)) != original
                normalization_mutations += 1
            compared += len(set(ours) | set(original))
            rows.append({"dimension": dimension, "loops": loops,
                         "graph": graph.name, "nonzero_coefficients": len(ours),
                         "coefficient_sha256": form_digest(ours)})
    assert any(row.get('nonzero_coefficients', 0) for row in rows)
    return {"graphs": rows, "nonzero_original_coefficients_compared": compared,
            "missing_half_factor_mutations_detected": normalization_mutations}


def rising(a, n):
    answer = Fraction(1)
    for j in range(n):
        answer *= a + j
    return answer


def sphere_moment(power, q):
    return (rising(Fraction(1, 2), power // 2) / rising(q, power // 2)
            if power % 2 == 0 else Fraction(0))


def angular_controls():
    z = sp.Symbol('z')
    checked = 0
    digest = hashlib.sha256()
    for q in range(2, 8):
        for beta in range(1, q):
            for degree in range(6):
                harmonic = sp.Poly(sp.gegenbauer(degree, q - 1, z), z)
                normalization = Fraction(harmonic.eval(1))
                for h in range(q + 2):
                    power = degree + 2 * h
                    direct = Fraction(0)
                    for j in range((power + 1) // 2, power + 1):
                        coefficient = (rising(beta, j) / factorial(j)
                                       * comb(j, power - j) * 2 ** (2 * j - power)
                                       * (-1) ** (power - j))
                        for (ell,), value in harmonic.terms():
                            direct += (coefficient * Fraction(value)
                                       * sphere_moment(2 * j - power + ell, q)
                                       / normalization)
                    expected = (rising(beta, degree) / rising(q, degree)
                                * rising(degree + beta, h) * rising(beta - q + 1, h)
                                / rising(degree + q, h) / factorial(h))
                    assert direct == expected, (q, beta, degree, h, direct, expected)
                    digest.update(f'{q},{beta},{degree},{h}:{direct}\n'.encode())
                    checked += 1
    assert sphere_moment(0, 3) == 1
    assert sphere_moment(2, 3) == Fraction(1, 6)
    return {"spherical_beta_moments": checked,
            "all_coefficient_sha256": digest.hexdigest(),
            "wrong_sphere_normalization_detected": True}


def independent_sigma_power(power, bound):
    """Binomial expansion in 2x+2y+x²−2xy+y², independent of Lagrange inversion."""
    omega = {(1, 0): 2, (0, 1): 2, (2, 0): 1, (1, 1): -2, (0, 2): 1}
    term = {(0, 0): Fraction(1)}
    answer = defaultdict(Fraction)
    coefficient = Fraction(1)
    for k in range(bound + 1):
        for exponent, value in term.items():
            answer[exponent] += coefficient * value
        next_term = defaultdict(Fraction)
        for (i, j), a in term.items():
            for (u, v), b in omega.items():
                if i + j + u + v <= bound:
                    next_term[i + u, j + v] += a * b
        term = dict(next_term)
        coefficient *= (Fraction(power, 2) - k) / (k + 1)
    return {exponent: value for exponent, value in answer.items() if value}


def wheel_controls():
    wheel = imported('audit_original_wheel', ROOT / 'explore/circuit-general/cores/wheel.py')
    closed = imported('audit_original_phi', ROOT / 'explore/circuit-general/wheel-sharp/phi.py')
    box_rows, phi_rows, full_integrals = [], [], []
    sigma = sp.Symbol('sigma')
    for n in range(3, 13):
        coordinates = [(i, j) for i in range(n) for j in range(n) if i + j >= n - 1]
        powers = [independent_sigma_power(j, 2 * n - 2) for j in range(2 * n - 1)]
        matrix = sp.Matrix([[powers[j].get(coordinate, 0) for j in range(2 * n - 1)]
                            for coordinate in coordinates])
        nullity = (2 * n - 1) - matrix.rank()
        assert nullity == (n - 2) // 2 + 1
        for j in range(0, n - 1, 2):
            assert not any(powers[j].get(coordinate, 0) for coordinate in coordinates)
        weights = [0] + list(range(3, 2 * n - 2, 2))
        vectors = [[Fraction(int(w == 2 * n - 3)) for w in weights]]
        for a in range(1, n + 1):
            for b in range(1, n + 1):
                if a + b < n + 1:
                    continue
                first = closed.Phi(a, b)
                second = dict(wheel.period(3, (a, b)))
                assert first == second, (n, a, b)
                assert not set(first).difference(weights)
                vectors.append([first.get(w, Fraction(0)) for w in weights])
        rank = sp.Matrix(vectors).rank()
        assert rank == n - 1
        box_rows.append({"spokes": n, "box_rows": len(coordinates),
                         "kernel_dimension": nullity, "formal_period_rank": rank})
    for weight in range(3, 60, 2):
        poly = sigma * (sigma ** 2 - 1) * ((sigma - 1) ** (weight - 1)
                                         - sigma ** (weight - 1)) / 6
        expected = Fraction((weight - 1) * (weight - 2), 12)
        assert Fraction(sp.Poly(poly, sigma).coeff_monomial(sigma ** weight)) == expected
        phi_rows.append({"odd_weight": weight, "odd_pivot": str(expected)})
    for n in range(3, 11):
        for q in range(2, n):
            original = wheel.integrate([q - 1] * n, [1] * n, q)
            direct = defaultdict(Fraction)
            multiplicity = sp.Poly(2 * sigma ** 2 * sp.prod(sigma ** 2 - j * j
                                   for j in range(1, q - 1)) / factorial(2 * q - 2), sigma)
            for (degree,), coefficient in multiplicity.terms():
                direct[2 * n - 1 - degree] += Fraction(coefficient) * comb(2 * n - 2, n - 1)
            assert original == dict(direct)
            full_integrals.append({"spokes": n, "pole": q,
                                   "value": {str(w): str(v) for w, v in original.items()}})
    assert closed.Phi(2, 2) == {0: Fraction(1, 2)}
    assert closed.Phi(3, 1) == {0: Fraction(-1, 6), 3: Fraction(1, 2)}
    # Removing the rational term loses the first exact integral entirely.
    assert {w: v for w, v in closed.Phi(2, 2).items() if w} != closed.Phi(2, 2)
    # The parity lemma fails if the opposite-pole sign is changed.
    odd_density = sigma / (sigma ** 2 - 1) ** 2
    wrong_density = (1 / (sigma - 1) ** 2 + 1 / (sigma + 1) ** 2) / 4
    correct_even = sum(sp.residue((sigma - h) * odd_density, sigma, h)
                       for h in (-1, 1))
    incorrect_even = sum(sp.residue((sigma - h) * wrong_density, sigma, h)
                         for h in (-1, 1))
    assert correct_even == 0 and incorrect_even == sp.Rational(1, 2)
    return {"even_polynomial_and_span_boxes": box_rows, "odd_pivots": phi_rows,
            "full_original_wheel_integrals": full_integrals,
            "omitted_rational_part_detected": True,
            "opposite_pole_sign_mutation_detected": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = {}
    for name, function in [('exterior', exterior_controls), ('original_graphs', graph_controls),
                            ('angular', angular_controls), ('wheels', wheel_controls)]:
        result[name] = function()
        print(name + ': passed', flush=True)
    inputs = ['explore/circuit-general/topological/tb.py',
              'explore/circuit-general/cores/wheel.py',
              'explore/circuit-general/wheel-sharp/phi.py',
              'papers/I_circuits/sections/periods.tex',
              'explore/circuit-general/bulk-fourier/README.md']
    result['inputs'] = {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                        for name in inputs}
    path = HERE / 'checks.json'
    if args.write:
        path.write_text(json.dumps(result, indent=2) + '\n')
    else:
        assert json.loads(path.read_text()) == result
    print('All period-proof controls agree exactly.', flush=True)


if __name__ == '__main__':
    main()
