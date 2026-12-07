"""Lower the complete K5 position integral before applying the first deletion."""

from collections import Counter, defaultdict
from contextlib import contextmanager
from functools import cache, lru_cache
from itertools import permutations, product
from math import factorial, prod
from operator import itemgetter
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy as sp

from boundary import (E5, FIELD, PRISM, PeriodCalculation, dual_routings, edge,
                      edge_order, form, read_vectors, signed_order, tagged, vector)
from k5_dimension import complete_momentum, gram_terms
from shift import dimension_shift


# The first squared distance is one. The twelve relabelings preserve the
# external pair and the position measure, including off the integer dimension.
FRAMES = tuple(itemgetter(*(edge(p[u], p[v]) for u, v in E5[1:]))
               for ends in ((0, 1), (1, 0)) for inside in permutations((2, 3, 4))
               for p in [ends + inside])


def canonical(weights):
    return (0,) + min(frame(weights) for frame in FRAMES)


@cache
def gram_polynomial():
    result = {}
    for powers, coefficient in gram_terms():
        integer = 16 * coefficient
        if integer.denominator != 1:
            raise ArithmeticError("16 times the Gram determinant must be integral.")
        result[powers] = int(integer)
    return result


@cache
def numerator_path(cut, order, missing):
    """Write the omitted distance as (p_i +/- p_j)^2 with the FORM vertex signs."""
    labels = (0,) + order
    sides = [PRISM[i] for i in edge_order(cut)]
    # A positively oriented primal difference points from the smaller vertex
    # to the larger. Its sign in a dual momentum is determined on each face.
    conditions = []
    for face in range(6):
        for vertex in range(5):
            terms = []
            for i, ((u, v), label) in enumerate(zip(sides, labels)):
                a, b = E5[label]
                if face in (u, v) and vertex in (a, b):
                    terms.append((i, (1 if face == u else -1) * (1 if vertex == b else -1)))
            if terms:
                conditions.append(terms)
    solutions = []
    for rest in product((-1, 1), repeat=8):
        signs = (1,) + rest
        if all(sum(signs[i]*c for i, c in terms) == 0 for terms in conditions):
            solutions.append(signs)
    signs, = solutions
    u, v = E5[missing]
    paths = []
    for mid in set(range(5)) - {u, v}:
        i, j = labels.index(edge(u, mid)), labels.index(edge(mid, v))
        relative = signs[i]*signs[j] * (1 if u < mid else -1) * (1 if mid < v else -1)
        paths.append((min(i, j), max(i, j), relative))
    return min(paths)


@lru_cache(maxsize=16384)
def cut_key(weights):
    missing = [i for i in range(1, 10) if weights[i] <= 0]
    power = -max(weights[i] for i in missing)
    choices = []
    for i in missing:
        if weights[i] != -power:
            continue
        for cut, order in dual_routings(i):
            path = numerator_path(cut, order, i) if power else ()
            choices.append((cut, tuple(weights[j] for j in order), power, path))
    return min(choices)


def cut_expression(powers, power, path):
    momenta = ["Q"] + [f"p{i}" for i in range(1, 9)]
    factors = []
    for p, n in zip(momenta[1:], powers):
        if n:
            factors.append(f"(1/({p}.{p}))^{n}" if n > 0 else f"({p}.{p})^{-n}")
    if power:
        i, j, sign = path
        p, r = momenta[i], momenta[j]
        factors.append(f"({p}.{p}+{r}.{r}{2*sign:+d}*{p}.{r})^{power}")
    return "*".join(factors) or "1"


def positive_deletion(weights):
    """All nine distances are present. No divisor used here vanishes at d=4."""
    adjacent = [(edge(2, j), edge(3, j)) for j in (0, 1, 4)]
    xy = edge(2, 3)
    frontier = {weights: FIELD.one}
    result = defaultdict(lambda: FIELD.zero)
    while frontier:
        following = defaultdict(lambda: FIELD.zero)
        for w, coefficient in frontier.items():
            if not coefficient:
                continue
            degree = 2*w[xy] + sum(w[i] for i, _ in adjacent)
            if min(w[1:]) < 1 or degree < 5:
                raise ArithmeticError("A full positive four-legged star is required.")
            factor = coefficient / FIELD([-2, 4-degree])
            for i, j in adjacent:
                for lower, sign in ((xy, 1), (j, -1)):
                    shifted = list(w)
                    shifted[i] += 1
                    shifted[lower] -= 1
                    shifted = tuple(shifted)
                    contribution = FIELD(sign*w[i])*factor
                    if shifted[lower] == 0:
                        result[cut_key(shifted)] += contribution
                    else:
                        following[shifted] += contribution
        frontier = following
    return {k: v for k, v in result.items() if v}


def lower(alpha, q):
    """Collect cut terms by dimension, retaining each negative propagator power."""
    complete_momentum(alpha, q)
    frontier = {canonical(tuple(q-a for a in alpha)): 1}
    layers, counts = {}, {}
    for h in range(q-1, 1, -1):
        terms = Counter()
        for weights, coefficient in frontier.items():
            for powers, integer in gram_polynomial().items():
                shifted = tuple(a-b for a, b in zip(weights, powers))
                terms[canonical(shifted)] += coefficient*integer
        frontier, cuts = {}, Counter()
        for weights, coefficient in terms.items():
            if coefficient:
                if min(weights[1:]) > 0:
                    frontier[weights] = coefficient
                else:
                    cuts[cut_key(weights)] += coefficient
        layers[h] = {k: FIELD(v) for k, v in cuts.items() if v}
        counts[h] = dict(full=len(frontier), cuts=len(layers[h]),
                         irreducible_numerators=sum(bool(k[2]) for k in layers[h]))
        if not frontier:
            break
    if frontier:
        cuts = defaultdict(lambda: FIELD.zero, layers.get(2, {}))
        for weights, coefficient in frontier.items():
            for key, value in positive_deletion(weights).items():
                cuts[key] += FIELD(coefficient)*value
        layers[2] = {k: v for k, v in cuts.items() if v}
    if any(signed_order(c) < 0 for layer in layers.values() for c in layer.values()):
        raise ArithmeticError("Unexpected singular coefficient before ordinary cut reduction.")
    return layers, counts


def combined_cut(directory, executable, layer, h):
    """Reduce each sum at its declared dimension before transporting the masters."""
    total = [FIELD.zero]*5
    for cut in (0, 1):
        groups = defaultdict(list)
        for (routing, powers, exponent, path), coefficient in sorted(layer.items()):
            if routing == cut:
                # Most coefficients are integers from the distance determinant.
                # Pull only the nonconstant rational function outside FORM.
                if coefficient.denom().degree() == 0 and coefficient.numer().degree() == 0:
                    scalar = FIELD.to_sympy(coefficient)
                    groups[FIELD.one].append(f"({scalar})*{cut_expression(powers, exponent, path)}")
                else:
                    groups[coefficient].append(cut_expression(powers, exponent, path))
        if not groups:
            continue
        factors = list(groups)
        jobs = tagged((i, "\n+".join(groups[f])) for i, f in enumerate(factors))
        output = form(directory, executable, f"lower{h}_{cut}", jobs, cut)
        rows = {} if output.strip() == "0" else read_vectors(output)
        for i, row in rows.items():
            for j, entry in enumerate(vector(row, h-2, PRISM)):
                total[j] += factors[i]*entry
    return total


def evaluate(solver: PeriodCalculation, alpha, q):
    layers, counts = lower(alpha, q)
    coordinates = [FIELD.zero]*5
    factor = FIELD.one
    for h in range(q-1, min(layers)-1, -1):
        d = FIELD([-2, 2*h])
        # We expanded 16 det S, whereas the normalized dimension shift uses 8 det S.
        factor /= FIELD(2)*prod((d-FIELD(i) for i in (1, 2, 3)), start=FIELD.one)
        if h not in layers or not layers[h]:
            continue
        if h not in solver.transfers:
            solver.transfers[h] = dimension_shift(solver.directory, solver.executable, h-2, PRISM)
        ordinary, transfer = solver.transfers[h]
        values = combined_cut(solver.directory, solver.executable, layers[h], h)
        for k in range(len(coordinates)):
            coordinates[k] += factor*sum((v*row[k] for v, row in zip(values, transfer)), FIELD.zero)
    norm = sp.Rational(prod(factorial(q-a-1) for a in alpha), factorial(q-1))
    return sp.expand(norm*solver.finite_part(ordinary, coordinates)), coordinates, counts


@contextmanager
def calculation(executable, forcer):
    with TemporaryDirectory(prefix="k5-four-dimensions-") as folder:
        scratch = Path(folder)
        for name in ("forcer", "forcer.h"):
            (scratch/name).symlink_to((forcer/name).resolve(strict=True))
        yield PeriodCalculation(scratch, executable)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int)
    parser.add_argument("powers", nargs=10, type=int, help="positive powers in lexicographic K5 edge order")
    parser.add_argument("--form", required=True, type=Path)
    parser.add_argument("--forcer", required=True, type=Path)
    args = parser.parse_args()
    with calculation(args.form, args.forcer) as solver:
        value, _, _ = evaluate(solver, args.powers, args.q)
    print(value)
