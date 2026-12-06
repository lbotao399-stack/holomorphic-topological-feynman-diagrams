"""Integrate the alternating path with one variable source or one polynomial current insertion."""

from fractions import Fraction
from functools import cache
from math import prod
from pathlib import Path
from random import Random
import sys

from flint import fmpq, fmpq_mpoly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "six-d-Q3"))
from matrix_unit_channel import original_times, path
from htk import Graph, brute


def determinant(a, b, c):
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def density_and_loads(sources, ratios):
    transported = [sources[0]]
    for middle, (_, s1, s2) in zip(sources[1:-1], ratios, strict=True):
        transported.append(
            tuple((1 - s1) * a + (1 - s2) * b for a, b in zip(transported[-1], middle))
        )
    end = tuple(-a - c for a, c in zip(transported[-1], sources[-1]))
    density = 1
    loads = []
    for j in reversed(range(len(ratios))):
        w = ratios[j][0]
        a, new, b = transported[j], transported[j + 1], sources[j + 1]
        density *= -((1 - w) ** 2) * determinant(a, b, end)
        loads.append(tuple(-(1 - w) * x for x in end))
        end = tuple(w * x + y - z - t for x, y, z, t in zip(end, new, a, b))
    loads.append(tuple(-x for x in end))
    return density, tuple(reversed(loads))


@cache
def path_order(tree):
    n = tree.order
    root = 2 * n + 1
    graph = Graph(root + 1, tree.edges)
    adj = {v: [] for v in range(root)}
    for a, b in tree.edges:
        if b != root:
            adj[a].append(b)
            adj[b].append(a)
    ends = [v for v in adj if len(adj[v]) == 1]
    if len(ends) != 2:
        raise ValueError(f"{tree.name} has a branched interaction tree")
    vertices = [min(ends)]
    while len(vertices) < root:
        v = vertices[-1]
        vertices.append(next(u for u in adj[v] if u not in vertices))
    assert {tree.edges[e][0] for e in tree.spokes} == set(vertices[::2])
    ordered_outputs = [vertices[0], *vertices[1::2], vertices[-1]]
    output_slots = tuple(tree.outputs.index(v) for v in ordered_outputs)
    ordered_spokes = tuple(tree.edges.index((v, root)) for v in vertices[::2])
    lookup = {frozenset(edge): i for i, edge in enumerate(tree.edges)}
    relabel = [*vertices, root]
    edge_order = [lookup[frozenset((relabel[i], relabel[j]))] for i, j in path(n)]
    rng = Random(6300 + n)
    sign = None
    for probe in range(4):
        ratios = []
        for _ in range(n):
            s1, s2 = sorted(rng.sample(range(1, 10), 2), reverse=True)
            ratios.append(
                (Fraction(rng.randrange(1, 10), 10), Fraction(s1, 10), Fraction(s2, 10))
            )
        times, jac = original_times(ratios)
        native = [0] * len(times)
        for i, t in zip(edge_order, times, strict=True):
            native[i] = t
        sources = (
            [(1, 0, 0)] + [(0, 1, 0)] * n + [(0, 0, 1)]
            if probe == 0
            else [
                tuple(rng.randrange(-4, 5) for _ in range(3)) for _ in ordered_outputs
            ]
        )
        lam = dict(zip(ordered_outputs, sources, strict=True))
        direct = (
            brute.density(graph, native, lam).rational()
            * jac
            * (-1) ** (n * (n + 1) // 2)
        )
        density, loads = density_and_loads(sources, ratios)
        if probe == 0:
            sign = direct / density
            assert sign in (-1, 1)
        assert direct == sign * density, (tree.name, direct, sign * density)
        currents = brute.currents(graph, native, lam)
        assert all(
            tuple(currents[e]) == load
            for e, load in zip(ordered_spokes, loads, strict=True)
        )
    return output_slots, tuple(ordered_spokes.index(e) for e in tree.spokes), int(sign)


CTX = fmpq_mpoly_ctx.get(
    ("x0", "x1", "x2", "p0", "p1", "p2", "w", "u", "v", "y0", "y1", "y2")
)
GEN = CTX.gens()
X, P, (W, U, V), Y = GEN[:3], GEN[3:6], GEN[6:9], GEN[9:]
ONE = CTX.constant(1)


def substitute(poly, start, values):
    gens = list(GEN)
    gens[start : start + len(values)] = values
    return poly.compose(*gens)


def monomial(vector, powers):
    return prod((x**e for x, e in zip(vector, powers) if e), start=ONE)


def in_current(poly):
    coefficients = {}
    for power, c in poly.terms():
        coefficients.setdefault(power[9:], {})[power[:9] + (0, 0, 0)] = c
    return ((e, CTX.from_dict(p)) for e, p in coefficients.items())


def integrate_box(poly):
    # 0 < u = 1-s1 < v = 1-s2 < 1, 0 < w < 1.
    weight = poly.integral(6).subs({6: 1})
    weight = substitute(weight.integral(7), 7, [V])
    return weight.integral(8).subs({8: 1})


def path_integral(tree, sources, spoke=-1, insertion=ONE, alternating_spokes=()):
    order, spoke_order, sign = path_order(tree)
    lam = [
        P
        if sources[i] is None
        else tuple(CTX.constant(fmpq(c.numerator, c.denominator)) for c in sources[i])
        for i in order
    ]
    mark = spoke_order[spoke] if spoke >= 0 else -1
    alternating = frozenset(spoke_order[s] for s in alternating_spokes)
    columns = (-1, 0, 1, 2) if alternating else ()
    if alternating and len(alternating) != len(columns):
        raise ValueError("The affine determinant has four spoke rows.")
    n = tree.order

    def factors(j, remaining, current):
        if j in alternating:
            for k, component in enumerate(remaining):
                entry = ONE if component == -1 else current[component]
                yield (-1) ** k * entry, remaining[:k] + remaining[k + 1 :]
        else:
            yield substitute(insertion, 3, current) if mark == j else ONE, remaining

    @cache
    def moment(j, powers, remaining):
        # Conditional suffix moment of the incoming current with left source X.
        if j == n:
            assert not remaining
            return monomial(tuple(-a - c for a, c in zip(X, lam[-1])), powers)
        b = lam[j + 1]
        advanced = tuple(U * a + V * c for a, c in zip(X, b))
        incoming = tuple(W * y + h - a - c for y, h, a, c in zip(Y, advanced, X, b))
        local = -((1 - W) ** 2) * determinant(X, b, Y) * monomial(incoming, powers)
        poly = CTX.constant(0)
        for entry, rest in factors(j + 1, remaining, tuple(-(1 - W) * y for y in Y)):
            for degree, coefficient in in_current(local * entry):
                poly += coefficient * transferred(j, degree, rest)
        return integrate_box(poly)

    @cache
    def transferred(j, degree, remaining):
        advanced = tuple(U * a + V * c for a, c in zip(X, lam[j + 1]))
        return substitute(moment(j + 1, degree, remaining), 0, advanced)

    result = CTX.constant(0)
    for entry, rest in factors(0, columns, tuple(-y for y in Y)):
        for e, c in in_current(entry):
            result += moment(0, e, rest) * c
    result = sign * substitute(result, 0, lam[0])
    transferred.cache_clear()
    moment.cache_clear()
    assert all(not any(k[:3] + k[6:]) for k, c in result.terms())
    return result
