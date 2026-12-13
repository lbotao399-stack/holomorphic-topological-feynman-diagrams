"""Weight-nine reduction for the Wagner graph by separate divisor bounds."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json
import sys

import networkx as nx

PARENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PARENT))
import residual
import routes

X = residual.X
EDGES = routes.SKEL["V8_4"]
ORDER = (0, 1, 2, 3, 5, 9, 6, 4, 7, 11, 8, 10)


def canonical(poly):
    return -poly if poly.leading_coefficient() < 0 else poly


def add_factors(target, value):
    if value:
        for p, n in value.factor()[1]:
            if len(p) > 1:
                p = canonical(p)
                target[str(p)] = p


def image(polys, permutation):
    variables = [X[i] for i in permutation]
    return [canonical(p.compose(*variables)) for p in polys]


def automorphisms():
    graph = nx.Graph(EDGES)
    ans = []
    for vertex in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter():
        action = tuple(EDGES.index(tuple(sorted((vertex[u], vertex[v])))) for u, v in EDGES)
        if set(action[x] for x in ORDER[:8]) == set(ORDER[:8]):
            ans.append(action)
    assert len(ans) == 4
    return sorted(ans)


def bounds(polys, i, all_coefficients):
    """Univariate leading and constant, discriminant and resultant divisors."""
    out = {}
    active = []
    for p in polys:
        deg = p.degrees()[i]
        if not deg:
            add_factors(out, p)
            continue
        active.append(p)
        coeff = defaultdict(dict)
        for exponents, c in p.terms():
            k = exponents[i]
            if all_coefficients or k in (0, deg):
                coeff[k][tuple(n if j != i else 0 for j, n in enumerate(exponents))] = c
        assert 0 in coeff and deg in coeff
        for terms in coeff.values():
            add_factors(out, residual.CTX.from_dict(terms))
        if deg > 1:
            disc = p.resultant(p.derivative(i), i)
            assert disc
            add_factors(out, disc)
    for f, g in combinations(active, 2):
        result = f.resultant(g, i)
        assert result
        add_factors(out, result)
    return out


def clique_bounds(polys, links, action):
    """Every maximal clique is treated separately, before taking any intersection."""
    ps = image(polys, action)
    graph = nx.Graph()
    graph.add_nodes_from(range(len(ps)))
    graph.add_edges_from(links)
    out8 = {str(p): p for p in ps}
    out9 = {}
    out10 = {}
    profile = Counter()
    for c in nx.find_cliques(graph):
        factors = [ps[i] for i in sorted(c)]
        degrees = [p.degrees()[7] for p in factors]
        assert max(degrees) <= 2 and degrees.count(2) <= 1
        current = bounds(factors, 7, True)
        out9.update(current)
        out10.update(bounds(list(current.values()), 11, False))
        profile[degrees.count(2)] += 1
    assert sum(profile.values()) == 20
    return (out8, out9, out10), dict(
        order=[action[i] for i in ORDER[:8]],
        cliques_by_quadratic_count=[profile[i] for i in (0, 1)],
        after_8=sorted(out8),
        after_9=sorted(out9),
        after_10=sorted(out10),
    )


def shared(bounds):
    common = set.intersection(*(set(b) for b in bounds))
    return {p: bounds[0][p] for p in sorted(common)}


def letters(polys, n):
    """Record limits of roots separately at each monomial scale."""
    j = ORDER[n]
    rem = ORDER[n + 1 :]

    def lead(p):
        return min((tuple(int(indices[k]) for k in rem), int(c)) for indices, c in p.terms())

    scales = defaultdict(Counter)
    for p in polys:
        assert p.degrees()[j] <= 1
        c = p.derivative(j)
        if not c:
            continue
        a, s = lead(p - X[j] * c)
        b, t = lead(c)
        val = tuple(x - y for x, y in zip(a, b))
        root = Fraction(-s, t)
        scales[val][root] += 1
    rows = []
    for val, counts in sorted(scales.items()):
        if Fraction(-1, 2) in counts:
            assert n == 9 and val == (0, 1) and set(counts) == {-1, Fraction(-1, 2)}
        else:
            assert set(counts) <= {-1, 1}
        rows.append(dict(valuation=val, roots={str(root): counts[root] for root in sorted(counts)}))
    return dict(edge=j, polynomials=len(polys), scales=rows)


def main():
    U = residual.kirchhoff("V8_4")
    star = residual.arms(U, EDGES, 0)
    assert tuple(star["indices"]) == ORDER[:3]
    p, links = [U], set()
    steps = []
    for n, j in enumerate(ORDER[:8]):
        steps.append(letters(p, n))
        p, links = residual.reduce_graph(p, links, j)
        if n == 2:
            x, y, z = X[:3]
            A = U.derivative(0).derivative(1)
            rest = U - A * (x * y + y * z + z * x)
            B, C, D = [rest.derivative(k) for k in range(3)]
            E = rest - x * B - y * C - z * D
            for factor in [A, B, C, D, E, (C + D - B) // 2, (B + D - C) // 2, (B + C - D) // 2]:
                unit, fs = factor.factor()
                assert unit == 1 and all(len(g) == 1 or g in p for g, m in fs)
    assert (len(p), len(links)) == (21, 83)
    rosters, certs = zip(*(clique_bounds(p, links, perm) for perm in automorphisms()))
    s8, s9, s10 = [shared(list(column)) for column in zip(*rosters)]
    assert len(s8) == 14 and len(s9) == 7
    steps.append(letters(list(s8.values()), 8))
    steps.append(letters(list(s9.values()), 9))
    direct = bounds(list(s9.values()), 11, False)
    final = shared([s10, direct])
    assert set(final) == {"x8 + x10", "x8 - x10"}
    steps.append(letters(list(final.values()), 10))
    assert any("-1/2" in r["roots"] for r in steps[9]["scales"])
    data = json.loads((PARENT / "routes.json").read_text())

    def outside(k):
        return [i for i in data[k] if routes.ROWS[i]["core"] == "V8_4"]

    bare = outside("bare_outside")
    first = outside("first_current_outside")
    assert (len(bare), len(first)) == (87, 90)
    return dict(
        order=ORDER,
        star=star,
        bare=bare,
        first=first,
        steps=steps,
        certificates=certs,
        shared8=sorted(s8),
        shared9=sorted(s9),
        shared10=sorted(s10),
        simple10=sorted(direct),
        final=sorted(final),
        weight_bound=1 + len(steps) - 3,
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
