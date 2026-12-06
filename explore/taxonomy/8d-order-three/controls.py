"""Independent original-resistance and composed-current checks."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import prod
from random import Random

from kernels import chart, graphs, kernel, value
from htk import brute, kernel_exact
from compositions import Brackets, composed
from cycle import trees
from rank import replay


def physical(g, sources, powers=None):
    n = g.order
    return (-1) ** (n * (n + 1) // 2) * kernel_exact(
        g.graph, dict(zip(g.outputs, sources, strict=True)), powers=powers, check=0)


def point(g, sources, times):
    charts = chart(g)
    rs = [sum(times[i] for i in es) for vs, es in charts.chains]
    x = [tuple(times[i] / r for i in es) for r, (vs, es) in zip(rs, charts.chains, strict=True)]
    lengths = list(map(len, x))
    if g.order == 1:
        scale, jac = rs[0], 1
    elif g.order == 2:
        scale = 1 / sum(1 / r for r in rs)
        w = tuple(scale / r for r in rs)
        x.append(w)
        jac = prod(w) ** -2
    else:
        a, b = (u*v/(u+v) for u, v in (rs[:2], rs[2:4]))
        scale = a + b + rs[4]
        x.append((a/scale, b/scale, rs[4]/scale))
        w = (a/rs[0], a/rs[1], b/rs[2], b/rs[3])
        x.extend((w[:2], w[2:]))
        jac = a*b / (scale * prod(w)) ** 2
    jac *= prod((r / scale) ** (l - 1) for r, l in zip(rs, lengths, strict=True))
    base = prod(xi ** exponent for block, exps in zip(x, charts.blocks, strict=True)
                for xi, exponent in zip(block, exps, strict=True))

    def measure(factors):
        return base * prod(sum(x[c][j] for j in support) for c, support in factors)

    point_times = [t / scale for t in times]
    lam = dict(zip(g.outputs, sources, strict=True))
    density = ((-1) ** (g.order * (g.order + 1) // 2)
               * brute.density(g.graph, point_times, lam).rational() * jac)
    actual = value(charts.terms(measure=measure), sources)
    assert density == actual, (g.name, density, actual)
    currents = brute.currents(g.graph, point_times, lam)
    for edge in g.spokes:
        coefficients = charts.currents[edge]
        predicted = [sum(s * sources[v][i] * prod(sum(x[c][j] for j in support) for c, support in fs)
                         for v, s, fs in coefficients) for i in range(4)]
        assert predicted == currents[edge]
    return actual


def direct_composition(inner, outer, cut, spoke, external):
    """Obtain the inner polynomial by rational finite differences, then integrate its moments natively."""
    out = external[:len(outer.outputs)]
    rest = external[len(outer.outputs):]
    def inner_value(mu):
        return physical(inner.diagram, (*rest[:cut], mu, *rest[cut:]))
    zero = (0,) * 4
    origin = inner_value(zero)
    coefs = {(): origin}
    units = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    positive = [inner_value(e) for e in units]
    for i, e in enumerate(units):
        neg = inner_value(tuple(-x for x in e))
        coefs[i,] = (positive[i] - neg) / 2
        coefs[i, i] = (positive[i] + neg) / 2 - origin
    for i, j in combinations_with_replacement(range(4), 2):
        if i != j:
            pair = tuple(a + b for a, b in zip(units[i], units[j]))
            coefs[i, j] = inner_value(pair) - positive[i] - positive[j] + origin
    test = (2, -1, 3, 5)
    assert inner_value(test) == sum(c * prod(test[i] for i in m) for m, c in coefs.items())
    edge = outer.spokes[spoke]
    total = 0
    for m, c in coefs.items():
        if c:
            powers = {(edge, i): m.count(i) for i in set(m)}
            total += c * physical(outer.diagram, out, powers)
    return total


def certificate():
    rng = Random(8734)
    original, mixed = {}, {}
    for n in (1, 2, 3):
        for g in graphs(n):
            samples = []
            for k in range(3):
                sources = [tuple(rng.randrange(-3, 4) for i in range(4)) for v in g.outputs]
                times = [Fraction(rng.randrange(1, 15), rng.randrange(1, 8)) for e in g.graph.edges]
                direct = physical(g, sources)
                assert value(kernel(g), sources) == direct
                samples.append(dict(integral=str(direct), density=str(point(g, sources, times))))
            assert any(Fraction(p["integral"]) for p in samples)
            original[g.name] = dict(terms=len(kernel(g)), checks=samples)
    for a in (1, 2):
        for inner, outer in product(trees(3 - a), trees(a)):
            samples = []
            for v, j in ((0, 0), (len(inner.outputs)-1, len(outer.spokes)-1)):
                p = tuple(tuple(rng.randrange(-4, 5) for i in range(4)) for k in range(9))
                total = direct_composition(inner, outer, v, j, p)
                candidate = Brackets(p).sum(composed(inner, outer, v, j), {tuple(range(9)): 1})
                assert total == candidate
                samples.append(dict(cut=v, spoke=j, value=str(total)))
            assert any(Fraction(s["value"]) for s in samples)
            mixed[outer.name + "|" + inner.name] = samples
    return dict(seed=8734, native_kernels=original, native_compositions=mixed)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = certificate()
    replay("controls.json", data, args.write)
    print("48 native integrals, 48 original-coordinate densities, 12 composed integrals")
