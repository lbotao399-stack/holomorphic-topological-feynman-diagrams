"""Recompute the local simplex rule and a complete three-loop insertion example."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import prod
from pathlib import Path
import json
import sys

from flint import fmpq, fmpq_mpoly_ctx
from fibres import ROOT, StarMeshFibre, integrate_blocks, polynomial_det

sys.path[:0] = [str(ROOT / "code"), str(ROOT / "explore/circuit-general/atlas")]
from htk import brute
from htk.conventions import sign_dy
from htk.graph import Graph
from htk.linalg import det
from polyreduce import Dual

HERE = Path(__file__).resolve().parent
PAIRS = ((0, 1), (0, 2), (1, 2))
STARS = StarMeshFibre([(0, 1, 2), (0, 1, 2)])
# Both stars point from the terminals into their centre. Root vertex 4 is the second centre.
GRAPH = Graph(5, [(0, 4), (1, 4), (2, 4), (2, 3), (0, 3), (1, 3), (0, 1)])
SLOTS = tuple(product(range(GRAPH.ne), range(2)))


def base_currents(source, u, v, w):
    total = [u * x - v * y for x, y in zip(*source)]
    pair = {PAIRS[0]: [w * y for y in total],
            PAIRS[1]: [x - y for x, y in zip(source[0], total)],
            PAIRS[2]: [x + y for x, y in zip(source[1], total)]}
    return pair, [(1 - w) * y for y in total]


def original_times(arguments):
    a, b, c, u, v, w = arguments
    effective = [(1 - u - v) / w, u, v]
    shares = [a, b, c]

    def arms(fractions):
        r, s, t = [length / share for length, share in zip(effective, fractions)]
        return [r * s / (r+s+t), r * t / (r+s+t), s * t / (r+s+t)]

    first = arms(shares)
    second = arms([1-x for x in shares])
    return second + [first[2], first[0], first[1], (1-u-v)/(1-w)]


def original_currents(source, arguments, one):
    a, b, c, u, v, w = arguments
    pair, direct = base_currents(source, u, v, w)
    local = STARS.currents(pair, [a, b, c], one)
    return local[3:] + [local[2], local[0], local[1], direct]


def signed_orientation(source):
    full_sources = list(source) + [[-x-y for x, y in zip(*source)], [0, 0]]
    signs = set()
    for ns in ((1, 3, 5, 2, 3, 4), (6, 4, 2, 1, 5, 3), (3, 5, 4, 6, 1, 7)):
        args = [Dual.var(F(n, 9), j, 6) for j, n in enumerate(ns)]
        times = original_times(args)
        t = [x.v for x in times]
        projective = det([t] + [[x.g[j] for x in times] for j in range(6)])
        if not projective:
            raise ArithmeticError("Singular change of resistance variables.")
        sign = (1 if projective > 0 else -1) * GRAPH.sigma()**2 * sign_dy(GRAPH.loops, 2)
        signs.add(sign)
        y = original_currents(source, args, Dual.const(F(1), 6))
        if [[x.v for x in row] for row in y] != brute.currents(GRAPH, t, full_sources):
            raise ArithmeticError("The directly grounded currents differ.")
        area = det([y[e][i].g for e in GRAPH.cotree() for i in range(2)])
        if sign * area != abs(projective) * brute.density(GRAPH, t, full_sources).rational():
            raise ArithmeticError("The original projective density differs.")
    if len(signs) != 1:
        raise ArithmeticError("Inconsistent chart orientation.")
    return signs.pop()


def completed_graph(source, words):
    ctx = fmpq_mpoly_ctx.get(("a", "b", "c", "u", "v", "w"))
    args = ctx.gens()
    one = ctx.constant(1)
    source = [[fmpq(str(x)) for x in row] for row in source]
    y = original_currents(source, args, one)
    minor = polynomial_det([[y[e][i].derivative(j) for j in range(6)]
                            for e in GRAPH.cotree() for i in range(2)], ctx)
    sign = signed_orientation([[F(str(x)) for x in row] for row in source])
    values = {}
    for word in words:
        integrand = minor * sign
        for e, i in word:
            integrand *= y[e][i]
        pushed = integrate_blocks(integrand, STARS.blocks)
        integrated = integrate_blocks(pushed, [(3, 4), (5,)])(*([0] * 6))
        values[word] = F(str(integrated))
    return sign, values


def local_control():
    """A four-terminal network with a two-dimensional simplex and one base tangent."""
    elements = ((0, 1, 2), (0, 2, 3), (2, 0))
    fibre = StarMeshFibre(elements)
    potentials = ((2, -1), (0, 3), (-2, 2), (1, 4))
    variation = ((-1, 2), (1, 1), (3, -2), (0, 1))
    conductance = {p: F(i+2, i+1) for i, p in enumerate(fibre.incidence)}

    def pairs(phi):
        return {(i,j): [g * (x-y) for x,y in zip(phi[i], phi[j])]
                for (i,j), g in conductance.items()}

    rows = ((0, 0), (4, 1), (2, 0))
    word = ((0, 1), (6, 0))
    proposed = F(str(fibre.form(pairs(potentials), [pairs(variation)], rows, word)))
    # Duffy chart x=u, y=(1-u)v. Five equally spaced interior nodes integrate
    # each univariate power through degree five; the Jacobian contributes 1-u.
    nodes = [F(i, 6) for i in range(1, 6)]
    weights = [F(i, 20) for i in (11, -14, 26, -14, 11)]
    if any(sum(w*x**k for x, w in zip(nodes, weights)) != F(1, k+1) for k in range(6)):
        raise ArithmeticError("Wrong rational quadrature rule.")
    direct = F(0)
    for (u, wu), (v, wv) in product(zip(nodes, weights), repeat=2):
        x = Dual.var(u, 0, 3)
        z = Dual.var(v, 1, 3)
        shares = [x, (1-x)*z, (1-x)*(1-z)]
        h = Dual.var(F(0), 2, 3)
        phi = [[a + h*b for a, b in zip(a0, b0)] for a0, b0 in zip(potentials, variation)]
        currents = []
        for l, element in enumerate(elements):
            def local_g(i, j):
                pair = tuple(sorted((i,j)))
                return conductance[pair] * (shares[l] if pair == (0,2) else 1)
            if len(element) == 2:
                i, j = element
                currents.append([local_g(i,j)*(a-b) for a,b in zip(phi[i],phi[j])])
                continue
            g = []
            for k, i in enumerate(element):
                j, m = element[(k+1)%3], element[(k+2)%3]
                gij, gim = local_g(i,j), local_g(i,m)
                g.append(gij + gim + gij*gim/local_g(j,m))
            centre = [sum(t*phi[i][s] for t,i in zip(g,element))/sum(g) for s in range(2)]
            currents += [[t*(p-o) for p,o in zip(phi[i],centre)] for t,i in zip(g,element)]
        area = det([currents[e][i].g for e,i in rows])
        direct += wu*wv*area*prod(currents[e][i].v for e,i in word)
    if direct != proposed or not direct:
        raise ArithmeticError(f"Four-terminal direct check failed: {direct}, {proposed}.")
    return {"terminal_count": 4, "fibre_dimension": 2, "differentials": rows,
            "current_word": word, "component": str(direct), "direct_points": 25}


def check(periods):
    words = [()] + [(s,) for s in SLOTS] + list(combinations_with_replacement(SLOTS, 2))
    sign, frame = completed_graph(((1, 0), (0, 1)), words)
    if frame[()] or not any(frame[(s,)] for s in SLOTS):
        raise ArithmeticError("The star exchange should kill the bare graph and preserve a marked moment.")
    # Direct period comparisons use the 7-edge Schwinger numerator and scalar K4 wheel periods.
    chosen = [(), ((4,0),), ((4,1),), ((2,1),(4,0)), ((5,1),(5,1)), ((0,1),(6,0))]
    generic = ((F(3,2), -2), (1, F(5,3)))
    _, extra = completed_graph(generic, chosen)
    determinant = generic[0][0]*generic[1][1] - generic[0][1]*generic[1][0]
    for word in chosen:
        expected = sum(frame[tuple(sorted((word[j][0], k) for j,k in enumerate(indices)))] *
                       prod(generic[k][word[j][1]] for j,k in enumerate(indices))
                       for indices in product(range(2), repeat=len(word)))
        if extra[word] != determinant**3 * expected:
            raise ArithmeticError("Transformation of an entire current tensor failed.")
    if periods:
        from htk.bulk_kernels import evaluate_bulk, BulkKernelValue
        full = list(generic) + [[-x-y for x,y in zip(*generic)], [0,0]]
        for word in chosen:
            result = evaluate_bulk(GRAPH, full, H=2, word=word, route="periods")
            if not isinstance(result, BulkKernelValue) or dict(result.coefficients) != (
                    {"1": extra[word]} if extra[word] else {}):
                raise ArithmeticError(f"The independent scalar-period route differs on {word}.")
    return {"edges": GRAPH.edges, "orientation": sign,
            "canonical_sources": [[1,0],[0,1],[-1,-1],[0,0],[0,0]],
            "bare": str(frame[()]), "first_currents": [[str(frame[((e,i),)]) for i in range(2)]
                                                        for e in range(GRAPH.ne)],
            "second_currents": [[list(s), list(t), str(frame[s,t])]
                                for s,t in combinations_with_replacement(SLOTS, 2)],
            "rational_source_period_controls": [[word, str(extra[word])] for word in chosen],
            "four_terminal_control": local_control()}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(check(periods=True)))
    output = HERE / "integrals.json"
    if args.write:
        output.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(output.read_text()):
        raise ArithmeticError("The recorded fibre integrals changed.")
    print("Three loops: bare, 14 first components, 105 second components; six independent scalar-period checks.")
    print("Four terminals:", result["four_terminal_control"])
