"""Independent complete two-loop U(1) assembly in the original field slots.

The main calculation imports neither the repository Wick engine nor its kernel
tables. It derives the six labelled kernels from spanning trees and Euler beta
integrals, and their signs from the original Gaussian differential forms.
Only --compare imports the older implementation, after the new results exist.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, factorial
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TIMES = sp.symbols("t0:5")
SOURCES = sp.symbols("l0:3")
BALANCED = SOURCES + (-sum(SOURCES),)
PAIRS = tuple(combinations(range(4), 2))


def component(edges, start, excluded=None):
    seen = {start}
    while True:
        enlarged = seen | {b for a, b in edges if a in seen and (a, b) != excluded}
        enlarged |= {a for a, b in edges if b in seen and (a, b) != excluded}
        if enlarged == seen:
            return seen
        seen = enlarged


def tree_data(edges):
    polynomial = 0
    currents = [0] * 5
    for selected in combinations(range(5), 3):
        tree = tuple(edges[i] for i in selected)
        if len(component(tree, 0)) != 4:
            continue
        monomial = sp.prod(TIMES[i] for i in range(5) if i not in selected)
        polynomial += monomial
        for i in selected:
            side = component(tree, edges[i][0], edges[i])
            currents[i] += monomial * sum(BALANCED[v] for v in side)
    return sp.expand(polynomial), tuple(sp.expand(y) for y in currents)


def incidence(edges):
    return sp.Matrix([[int(v == a) - int(v == b) for v in range(3)]
                      for a, b in edges])


@cache
def exterior_terms(edges, mark):
    """Exact ten-form coefficients before the centered real Gaussian."""
    rows = incidence(edges)
    unmarked = tuple(e for e in range(5) if e != mark)
    slots = tuple(range(6)) + tuple(6 + e for e in unmarked)
    terms = []
    for zedges in combinations(unmarked, 2):
        uedges = tuple(e for e in unmarked if e not in zedges)
        vectors = []
        for e in range(5):
            dz = [0] * 11
            du = [0] * 11
            dt = [0] * 11
            for v in range(3):
                dz[2 * v] = rows[e, v]
                du[2 * v + 1] = rows[e, v]
            dt[6 + e] = 1
            pair = (dz, du) if e == mark else ((dt, du) if e in zedges else (dz, dt))
            vectors.extend([[vector[k] for k in slots] for vector in pair])
        determinant = int(sp.Matrix(vectors).det())
        if determinant:
            # Two -bar(z) factors and two -u/2 factors give +1/4.
            terms.append((zedges, uedges, Fraction(determinant, 4)))
    return tuple(terms)


def gaussian_cofactor(edges, mark, times):
    """Coefficient of vertex-major dbar(z),du and the four retained dt's."""
    incidence_matrix = incidence(edges)
    laplacian = incidence_matrix.T * sp.diag(*(1 / t for t in times)) * incidence_matrix
    inverse = laplacian.inv()
    means = incidence_matrix * inverse * sp.Matrix(SOURCES)
    covariance = incidence_matrix * inverse * incidence_matrix.T / 2
    result = 0
    for zs, us, determinant in exterior_terms(edges, mark):
        result += sp.Rational(determinant.numerator, determinant.denominator) * means[zs[0]] * means[zs[1]] * covariance[us[0], us[1]]
    return sp.factor(result * times[mark] * sp.prod(times))


@cache
def orientation(edges):
    missing = next(pair for pair in PAIRS if pair not in edges)
    polynomial, _ = tree_data(edges)
    at_one = polynomial.subs(dict.fromkeys(TIMES, 1))
    values = []
    for mark in range(5):
        cofactor = gaussian_cofactor(edges, mark, (sp.Integer(1),) * 5)
        ratio = sp.cancel(-8 * at_one * cofactor / ((-1) ** mark * BALANCED[missing[0]] * BALANCED[missing[1]]))
        assert ratio in (-1, 1), (edges, mark, ratio)
        values.append(int(ratio))
    assert len(set(values)) == 1
    return values[0]


@cache
def half_gamma(n):
    assert n >= 0
    return Fraction(factorial(2 * n), 4 ** n * factorial(n))


@cache
def beta_split(i, j):
    return Fraction(factorial(i) * factorial(j), factorial(i + j + 1))


@cache
def moment(edges, word):
    """Full source polynomial for integral(prod original currents)/pi."""
    missing = next(pair for pair in PAIRS if pair not in edges)
    _, currents = tree_data(edges)
    polynomial = sp.Rational(orientation(edges), 2) * BALANCED[missing[0]] * BALANCED[missing[1]]
    for e in word:
        polynomial *= currents[e]
    paths = [tuple(e for e, edge in enumerate(edges) if v in edge) for v in missing]
    assert all(len(path) == 2 for path in paths)
    answer = defaultdict(Fraction)
    degree = len(word)
    for exponent, coefficient in sp.Poly(polynomial, *(TIMES + SOURCES)).terms():
        i, j = (exponent[e] for e in paths[0])
        k, ell = (exponent[e] for e in paths[1])
        scalar = (beta_split(i, j) * beta_split(k, ell) * half_gamma(degree - i - j)
                  * half_gamma(degree - k - ell) * half_gamma(i + j + k + ell - degree + 1)
                  / half_gamma(degree + 2))
        answer[exponent[5:]] += Fraction(coefficient) * scalar
    return {key: value for key, value in answer.items() if value}


def parity(letter):
    return int(letter[0] in ("c", "psi"))


def canonical(word):
    # Independent inversion-count implementation, not sequential pair removal.
    odd = [letter for letter in word if parity(letter)]
    if len(odd) != len(set(odd)):
        return 0, ()
    sign = (-1) ** sum(odd[i] > odd[j] for i in range(len(odd)) for j in range(i + 1, len(odd)))
    return sign, tuple(sorted(word))


def pairing(first, second):
    return frozenset((first[0], second[0])) in (frozenset(("B", "c")), frozenset(("phi", "psi")))


def derivatives(word, degree):
    if not word:
        return [(1, ())] if degree == 0 else []
    if len(word) == 1:
        return [(1, ((word[0][0], word[0][1] + degree),))]
    result = []
    for first in range(degree + 1):
        for coefficient, rest in derivatives(word[1:], degree - first):
            result.append((comb(degree, first) * coefficient,
                           ((word[0][0], word[0][1] + first),) + rest))
    return result


def add(output, word, coefficient):
    sign, ordered = canonical(word)
    if sign:
        output[ordered] = output.get(ordered, Fraction(0)) + sign * coefficient
        if not output[ordered]:
            del output[ordered]


def classical(polynomial):
    rules = {"c": [], "B": [(-1, (("psi", 0), ("phi", 0)))],
             "phi": [(1, (("c", 0), ("phi", 0)))],
             "psi": [(-1, (("c", 0), ("psi", 0)))]}
    result = {}
    for word, coefficient in polynomial.items():
        for j, (field, degree) in enumerate(word):
            before = (-1) ** sum(parity(letter) for letter in word[:j])
            for local, replacement in rules[field]:
                for leibniz, differentiated in derivatives(replacement, degree):
                    add(result, word[:j] + differentiated + word[j + 1:], coefficient * before * local * leibniz)
    return result


def classical_from_slots(polynomial):
    """The tree normalization is computed from one literal edge contraction."""
    interaction = (("psi", 0), ("c", 0), ("phi", 0))
    result = {}
    for word, coefficient in polynomial.items():
        joined = interaction + word
        for i, left in enumerate(interaction):
            for j, right in enumerate(word):
                if not pairing(left, right):
                    continue
                head = 3 + j
                order = (i, head) + tuple(k for k in range(len(joined)) if k not in (i, head))
                odd = [k for k in order if parity(joined[k])]
                sign = (-1) ** sum(odd[a] > odd[b] for a in range(len(odd)) for b in range(a + 1, len(odd)))
                surviving = interaction[:i] + interaction[i + 1:]
                for leibniz, differentiated in derivatives(surviving, right[1]):
                    add(result, differentiated + word[:j] + word[j + 1:], coefficient * sign * leibniz)
    return result


def contraction_patterns(edges, words):
    def extend(index, used, pairs):
        if index == len(edges):
            yield tuple(pairs)
            return
        v, w = edges[index]
        for i, x in enumerate(words[v]):
            for j, y in enumerate(words[w]):
                if (v, i) not in used and (w, j) not in used and pairing(x, y):
                    yield from extend(index + 1, used | {(v, i), (w, j)}, pairs + [((v, i), (w, j))])
    return extend(0, set(), [])


@cache
def assemble(input_word):
    interaction = (("psi", 0), ("c", 0), ("phi", 0))
    words = (interaction,) * 3 + (input_word,)
    positions = tuple((v, i) for v, word in enumerate(words) for i in range(len(word)))
    letters = {position: words[position[0]][position[1]] for position in positions}
    output = {}
    records = []
    for missing in PAIRS:
        edges = tuple(edge for edge in PAIRS if edge != missing)
        for pattern in contraction_patterns(edges, words):
            used = set(sum((tuple(pair) for pair in pattern), ()))
            survivors = tuple(position for position in positions if position not in used)
            order = sum((tuple(pair) for pair in pattern), ()) + survivors
            odd_order = [positions.index(position) for position in order if parity(letters[position])]
            wick = (-1) ** sum(odd_order[i] > odd_order[j] for i in range(len(odd_order)) for j in range(i + 1, len(odd_order)))
            current_word = tuple(e for e, pair in enumerate(pattern) for position in pair for _ in range(letters[position][1]))
            tail_sign = (-1) ** sum(letters[pair[0]][1] for pair in pattern)
            grouped = tuple(tuple(letters[position] for position in survivors if position[0] == v) for v in range(4))
            contribution = {}
            for powers, value in moment(edges, tuple(sorted(current_word))).items():
                options = [derivatives(grouped[v], powers[v]) for v in range(3)]
                for differentiated in product(*options):
                    coefficient = Fraction(wick * tail_sign, factorial(3)) * value
                    final = ()
                    for leibniz, part in differentiated:
                        coefficient *= leibniz
                        final += part
                    final += grouped[3]
                    add(contribution, final, coefficient)
            for word, coefficient in contribution.items():
                add(output, word, coefficient)
            records.append({"missing": missing, "pairs": pattern, "wick_sign": wick,
                            "tail_sign": tail_sign, "current_word": current_word,
                            "survivors": survivors, "output": printable(contribution)})
    return output, records


def quantum(polynomial):
    result = {}
    for word, coefficient in polynomial.items():
        for image, value in assemble(word)[0].items():
            add(result, image, coefficient * value)
    return result


def printable(polynomial):
    return [{"word": list(word), "coefficient": str(coefficient)} for word, coefficient in sorted(polynomial.items())]


def verify(compare=False, write=False, symbolic=False):
    checks = {"graphs": [], "operators": [], "ward_checks": 0, "comparison_polynomials": 0}
    for missing in PAIRS:
        edges = tuple(edge for edge in PAIRS if edge != missing)
        polynomial, currents = tree_data(edges)
        incidence_matrix = incidence(edges)
        assert all(sp.expand(x) == 0 for x in incidence_matrix.T * sp.Matrix(currents) - polynomial * sp.Matrix(SOURCES))
        checks["graphs"].append({"missing": missing, "edges": edges, "orientation": orientation(edges),
                                 "bare_over_pi": [{"powers": key, "coefficient": str(value)} for key, value in sorted(moment(edges, ()).items())]})
        if symbolic:
            for mark in range(5):
                actual = gaussian_cofactor(edges, mark, TIMES)
                expected = (-orientation(edges) * (-1) ** mark * TIMES[mark] * sp.prod(TIMES) ** 2
                            * BALANCED[missing[0]] * BALANCED[missing[1]] / (8 * polynomial))
                assert sp.cancel(actual - expected) == 0
    checks["symbolic_gaussian_marks"] = 30 if symbolic else 0
    selected = [(("B", 0), ("B", 0)),
                (("B", 0), ("B", 0), ("c", 1)),
                (("B", 0), ("phi", 1), ("psi", 0))]
    expected = [{(("c", 2),): Fraction(2, 3)},
                {(("c", 1), ("c", 2)): Fraction(-2, 3)},
                {(("c", 1), ("c", 2)): Fraction(1, 6)}]
    for word, target in zip(selected, expected):
        image, records = assemble(word)
        assert image == target, (word, image, target)
        checks["operators"].append({"input": word, "output": printable(image), "contractions": records})
    cocycle = {selected[1]: Fraction(-1, 2), selected[2]: Fraction(1)}
    assert classical(cocycle) == {}
    assert quantum(cocycle) == {(("c", 1), ("c", 2)): Fraction(1, 2)}
    checks["cocycle"] = {"input": printable(cocycle), "classical": [], "quantum": printable(quantum(cocycle))}
    # Complete local Ward check in a declared finite jet box. These are actual
    # polynomial identities, including contractions between surviving letters.
    alphabet = tuple((name, degree) for name in ("B", "c", "phi", "psi") for degree in range(3))
    for size in range(4):
        for raw in combinations_with_replacement(alphabet, size):
            sign, word = canonical(raw)
            if not sign or sum(degree for _, degree in word) > 2:
                continue
            original = {word: Fraction(1)}
            assert classical_from_slots(original) == classical(original)
            assert classical(classical(original)) == {}
            ward = classical(quantum(original))
            for image, value in quantum(classical(original)).items():
                add(ward, image, value)
            assert ward == {}, (word, ward)
            checks["ward_checks"] += 1
    if compare:
        sys.path.insert(0, str(ROOT / "explore/physics/3dN2-supercharge"))
        import ht3d
        legacy = ht3d.load_kernels(4)
        for edges, (moments, _) in legacy.items():
            for degree in range(3):
                for word in combinations_with_replacement(range(5), degree):
                    powers = tuple(word.count(e) for e in range(5))
                    assert moment(edges, word) == {key: value for key, value in moments.get(powers, {}).items() if value}
                    checks["comparison_polynomials"] += 1
        theory = ht3d.Theory(1, {}, [(1, [{(0, 0): 1}])])
        engine = ht3d.Engine(theory, kernels=legacy, M=2)
        names = {"B": "B", "c": "c", "phi": "p0", "psi": "s0"}
        for word, target in zip(selected, expected):
            converted = tuple((names[name], 0, degree) for name, degree in word)
            actual = engine.Q2({converted: Fraction(1)})
            goal = {tuple((names[name], 0, degree) for name, degree in image): value for image, value in target.items()}
            assert actual == goal
    text = json.dumps(checks, indent=2)
    if write:
        (HERE / "certificate.json").write_text(text + "\n")
    elif (HERE / "certificate.json").exists():
        saved = json.loads((HERE / "certificate.json").read_text())
        # Optional checks change receipt metadata, never the exact calculations.
        for key in ("graphs", "operators", "cocycle", "ward_checks"):
            assert json.loads(text)[key] == saved[key]
    print(json.dumps({"gaussian_marks": 30, "symbolic_gaussian_marks": checks["symbolic_gaussian_marks"],
                      "ward_checks": checks["ward_checks"], "comparison_polynomials": checks["comparison_polynomials"],
                      "pattern_counts": [len(row["contractions"]) for row in checks["operators"]],
                      "nonzero_patterns": [sum(bool(p["output"]) for p in row["contractions"]) for row in checks["operators"]],
                      "outputs": [row["output"] for row in checks["operators"]],
                      "cocycle_output": checks["cocycle"]["quantum"]}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--compare", action="store_true")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--symbolic", action="store_true")
    args = parser.parse_args()
    verify(args.compare, args.write, args.symbolic)
