"""Exact remaining bulk forms and the untraced ordinary Wilson crossing.

The ghost terms are retained as the full Batalin--Vilkovisky propagator
form. Dropping them is an explicit rejected negative control. No fusion
identity determines a graph integral in this file.
"""

from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verify_two_vertex import H, signed_bulk, zero
from angular_exchanges import no_inversions


def wedge(left, right):
    output = defaultdict(lambda: 0)
    for first, a in left.items():
        for second, b in right.items():
            if first & second:
                continue
            sign = (-1)**sum((second & ((1 << bit)-1)).bit_count()
                            for bit in range(first.bit_length()) if first & (1 << bit))
            output[first | second] += sign*a*b
    return {mask: sp.expand(value) for mask, value in output.items() if sp.expand(value) != 0}


def multiply(forms):
    output = {0: 1}
    for form in forms:
        output = wedge(output, form)
    return output


def difference_form(first, second, coordinate):
    return {1 << (3*first+coordinate): 1, 1 << (3*second+coordinate): -1}


def propagator_numerator(points, edge, sector=None):
    """CWY (4.5), retaining the complete exterior numerator.

    sector selects the endpoint form degrees only for the explicit
    gauge/ghost cancellation check; the final graph always sums all.
    """
    first, second = edge
    differences = [points[first][j]-points[second][j] for j in range(3)]
    differentials = [difference_form(first, second, j) for j in range(3)]
    output = defaultdict(lambda: 0)
    for coefficient, left, right in ((differences[0], 1, 2),
                                      (differences[1], 2, 0),
                                      (2*differences[2], 0, 1)):
        for mask, value in wedge(differentials[left], differentials[right]).items():
            if sector is not None:
                first_degree = (mask & (7 << (3*first))).bit_count()
                second_degree = (mask & (7 << (3*second))).bit_count()
                if (first_degree, second_degree) != sector:
                    continue
            output[mask] += coefficient*value
    return {mask: sp.expand(value) for mask, value in output.items() if sp.expand(value) != 0}


def contraction(form, vector):
    output = defaultdict(lambda: 0)
    for mask, coefficient in form.items():
        for bit, value in enumerate(vector):
            if mask & (1 << bit):
                sign = (-1)**(mask & ((1 << bit)-1)).bit_count()
                output[mask ^ (1 << bit)] += sign*value*coefficient
    return {mask: sp.expand(value) for mask, value in output.items() if sp.expand(value) != 0}


def original_forms():
    points = [sp.symbols(f"x{v} y{v} barz{v}") for v in range(3)]
    edges = [(0, 1), (1, 2), (2, 0)]
    full = [propagator_numerator(points, edge) for edge in edges]
    vector = [coefficient*coordinate for point in points
              for coefficient, coordinate in zip((1, 1, 2), point)]
    for form in full:
        assert not contraction(form, vector)
        assert not wedge(form, form)
    assert not multiply(full)

    # With one external one-form at each vertex there are exactly three
    # compatible edge-degree assignments: the gauge loop and the two
    # oriented ghost loops. They cancel as full forms, not after a trace.
    sectors = []
    for assignments in product(((2, 0), (1, 1), (0, 2)), repeat=3):
        degrees = [0, 0, 0]
        for (first, second), assignment in zip(edges, assignments):
            degrees[first] += assignment[0]
            degrees[second] += assignment[1]
        if degrees != [2, 2, 2]:
            continue
        form = multiply([propagator_numerator(points, edge, assignment)
                         for edge, assignment in zip(edges, assignments)])
        sectors.append((assignments, form))
    assert len(sectors) == 3
    assert all(form for _, form in sectors)
    combined = defaultdict(lambda: 0)
    for _, form in sectors:
        for mask, value in form.items():
            combined[mask] += value
    assert all(sp.expand(value) == 0 for value in combined.values())
    print("Triangle: complete symbolic propagator product is zero; its nonzero gauge sector and both ghost orientations cancel in every coefficient.")

    # K4 with its missing edge between the two Wilson attachments.
    # Exact integer controls complement the general degree proof: five
    # two-forms use only nine relative partial differentials.
    diamond = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]
    nonzero_gauge = 0
    for sample in range(1, 6):
        positions = [[(v+1)**(j+1)+(sample+3)*(v+2)**(j+2)+j*sample
                      for j in range(3)] for v in range(4)]
        assert not multiply([propagator_numerator(positions, edge) for edge in diamond])
        gauge = multiply([propagator_numerator(positions, edge, (1, 1)) for edge in diamond])
        nonzero_gauge += bool(gauge)
    assert nonzero_gauge
    print(f"Four-vertex graph: full products vanish at all five exact controls; dropping ghost sectors gives a nonzero polynomial in {nonzero_gauge} controls.")

    # A degree count exhausts the simple bulk possibilities after
    # tadpoles and parallel propagator products have been removed.
    possibilities = []
    for vertices in range(1, 5):
        possible_edges = list(combinations(range(vertices), 2))
        for direct_exchanges in range(4):
            endpoint_count = 6-vertices-2*direct_exchanges
            internal_edges = 2*vertices-3+direct_exchanges
            if endpoint_count < 0 or not 0 <= internal_edges <= len(possible_edges):
                continue
            for edges_ in combinations(possible_edges, internal_edges):
                degrees = [sum(v in edge for edge in edges_) for v in range(vertices)]
                if any(degree > 3 for degree in degrees):
                    continue
                endpoints = [3-degree for degree in degrees]
                assert sum(endpoints) == endpoint_count
                kind = ("same-line pair" if any(number >= 3 for number in endpoints)
                        else "vacuum" if not endpoint_count
                        else "two-vertex tree" if vertices == 2
                        else "triangle" if vertices == 3
                        else "four-vertex graph")
                possibilities.append((vertices, direct_exchanges, kind))
    counts = {kind: sum(row[2] == kind for row in possibilities)
              for kind in sorted({row[2] for row in possibilities})}
    assert counts == {"four-vertex graph": 6, "same-line pair": 1,
                      "triangle": 1, "two-vertex tree": 1, "vacuum": 1}
    print("All simple labeled bulk graphs at cubic order classified:", counts)


def complete_bare_crossing():
    theta = sp.symbols("theta", real=True)
    N = sp.symbols("N", positive=True, integer=True)
    a, b = no_inversions(theta), no_inversions(sp.pi-theta)
    exchanges = (
        a/3+(N*N/6-sp.Rational(1, 3))*b-sp.Rational(1, 6)+1/(2*N*N),
        -N*a/3+N*b/6+N/3-N*theta/(2*sp.pi)+theta/(2*sp.pi*N)-1/(2*N)-1/(6*N**3),
    )
    bulk = ((H(theta)*(4-N*N)+N*N*signed_bulk(theta))/4,
            (-3*N*H(theta)-N*signed_bulk(theta))/4)
    complete = (
        N*N*theta*theta/(4*sp.pi**2)-theta/sp.pi+sp.Rational(1, 3)
        +1/(2*N*N)-N*N/36-N*N/(12*sp.pi**2),
        -N*theta*theta/(4*sp.pi**2)+N*theta/(2*sp.pi)+theta/(2*sp.pi*N)
        -1/(2*N)-1/(6*N**3)-5*N/36+N/(12*sp.pi**2),
    )
    for exchange, interaction, target in zip(exchanges, bulk, complete):
        zero(exchange+interaction-target)
    zero(N*complete[0]+N*N*complete[1]
         +(N*N-1)/(3*N)-N*(N*N-1)*(theta/(2*sp.pi)-sp.Rational(1, 6)))
    print("Complete untraced bare cubic crossing derived directly from all original graph integrals; both coefficients and the existing trace agree.")

    # The ratio uses the independently integrated lower-order coefficients.
    h, z = sp.symbols("h z", nonzero=True)
    identity = (1-h/(N*z)
                +h*h/z**2*(sp.Rational(1, 2)*(1+1/N**2)-theta/(2*sp.pi))
                +h**3/z**3*complete[1])
    swap = (h/z+h*h/z**2*(N*theta/(2*sp.pi)-1/N)
            +h**3/z**3*complete[0])
    defect = N*N/36+N*N/(12*sp.pi**2)+sp.Rational(1, 6)
    ratio = sp.series(swap/identity, h, 0, 4).removeO()
    target = h/z+N*theta*h*h/(2*sp.pi*z*z)
    target += (N*N*theta*theta/(4*sp.pi**2)-defect)*h**3/z**3
    zero(ratio-target)
    u, v = sp.symbols("u v", nonzero=True)
    def U(argument):
        return h/argument-defect*h**3/argument**3
    relation = sp.expand(U(u)*U(v)-U(u+v)*(U(u)+U(v)))
    zero(relation.coeff(h, 2))
    zero(relation.coeff(h, 4)+defect*(u*u+u*v+v*v)/(u*u*v*v*(u+v)**2))
    # The possible identical line-local derivative coupling contributes
    # the sum of the second derivative at either end of one exchange.
    z1, z2 = sp.symbols("z1 z2")
    zero(sp.diff(1/(z1-z2), z1, 2)+sp.diff(1/(z1-z2), z2, 2)
         -4/(z1-z2)**3)
    print("The ordinary bare crossing has a nonzero fourth-order Yang--Baxter defect. Its cancellation is a quantum-line gate, not an unevaluated ordinary bulk graph.")


if __name__ == "__main__":
    original_forms()
    complete_bare_crossing()
    print("All remaining ordinary bulk graph forms and full untraced assembly passed.")
