"""Physical six- and eight-loop checks in the original edge order."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import prod
from pathlib import Path
import json
import sys

from flint import fmpz_mat
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT/"code"), str(HERE.parent/"cores")]
from htk import brute
from htk.bulk_kernels import _check_admissible, evaluate_bulk
from htk.graph import Graph
from htk.linalg import perm_sign
from htk.parallel_paths import find_paths, integrate_paths


def core(name):
    bank = HERE.parent/"topological-completion"/(name+"_complete_polynomials.json")
    return Graph(6, json.loads(bank.read_text())["edges"])


def child(parent, edge, count):
    a, b = parent.edges[edge]
    added = [leg for v in range(parent.nv, parent.nv+count) for leg in ((a,v), (v,b))]
    return Graph(parent.nv+count, parent.edges+added)


def kernel(graph, sources, edges=()):
    return evaluate_bulk(graph, [[s] for s in sources], H=1, T=1,
                         word=tuple((e,0) for e in edges), period_timeout=300)


def marked_density(graph, times, sources, edge, order):
    """Grounded vertex covariance, with repeated real edge slots in the omitted cofactor."""
    y = [row[0] for row in brute.currents(graph, times, [[s] for s in sources])]
    response = [row+[F(0)] for row in brute.response(graph, times)]
    covariance = [[(row[u]-row[v])/(2*t) for (u,v), t in zip(graph.edges,times)]
                  for row in response]
    @lru_cache(maxsize=None)
    def wick(slots):
        if not slots:
            return 1
        first, rest = slots[0], slots[1:]
        return sum(covariance[first][f]*wick(rest[:i]+rest[i+1:]) for i,f in enumerate(rest))

    cycles = graph.cycle_matrix()
    def minor(slots):
        return int(fmpz_mat([[row[e] for e in slots] for row in cycles]).det()) if slots else 1
    indices = tuple(i for i in range(graph.ne) if i != edge)
    coefficient = F(0)
    for top in combinations(indices, graph.loops):
        top_minor = minor(top)
        if not top_minor:
            continue
        hol = tuple(i for i in indices if i not in top)
        orientation = perm_sign([indices.index(i) for i in top+hol])
        constant = orientation*top_minor*minor(hol)
        if constant:
            coefficient += constant*prod(y[i] for i in hol)*wick(tuple(sorted(top+(edge,)*order)))
    u = brute.symanzik_U(graph, times)
    return brute.Density((-1)**edge*coefficient/(times[edge]*u), u)


def original_cofactors(name, edge, p):
    parent = core(name)
    k = len(p)
    graph = child(parent, edge, k)
    a, b = parent.edges[edge]
    sources = [F(v) for v in (1,2,-1,3,-2,-3-sum(p))]+list(p)
    for seed in (1, 3):
        times = [F(seed*i+2, (i+seed)%5+1) for i in range(1,graph.ne+1)]
        pairs = list(zip(times[parent.ne::2], times[parent.ne+1::2]))
        totals = [times[edge]]+[u+v for u,v in pairs]
        resistance = 1/sum(1/t for t in totals)
        r = [resistance/t for t in totals]
        x = [u/(u+v) for u,v in pairs]
        base = sources[:parent.nv]
        base[a] += sum((1-xi)*pi for xi,pi in zip(x,p))
        base[b] += sum(xi*pi for xi,pi in zip(x,p))
        lengths = times[:parent.ne]
        lengths[edge] = resistance
        marked = marked_density(parent, lengths, base, edge, k)
        jacobian = resistance**(2*k)/(r[0]**2*prod(s**3 for s in r[1:]))
        predicted = brute.Density((-1)**(k//2)*prod(p)*resistance**(k//2)*marked.coeff/jacobian,
                                  marked.radicand*prod(r[1:])/r[0])
        actual = marked_density(graph, times, sources, parent.ne, 0)
        assert actual.coeff and predicted.same_as(actual)
        if k == 2:
            assert actual.same_as(brute.density(graph, times, [[s] for s in sources],
                                                T=1, check_basic=True))
        currents = brute.currents(parent, lengths, [[s] for s in base])
        j = currents[edge][0]
        currents[edge][0] *= r[0]
        for share, split, pi in zip(r[1:], x, p):
            currents += [[share*j-(1-split)*pi], [share*j+split*pi]]
        assert currents == brute.currents(graph, times, [[s] for s in sources])
    print(name, graph.loops, "loops: two original grounded cofactors and all original currents", flush=True)


def bipartite_cancellation():
    edges = [(0,7),(7,3)]+[(i,j) for i in range(3) for j in range(3,7) if (i,j) != (0,3)]
    graph = Graph(8,edges)
    sources = (1,2,-1,2,1,-1,1,-5)
    perm = [edges.index(tuple({4:6,6:4}.get(v,v) for v in edge)) for edge in edges]
    assert perm_sign(perm) == -1
    for power in (0,1,2,3):
        for edge in (0,1):
            answer = kernel(graph, sources, (edge,)*power)
            assert not answer.coefficients and answer.evidence["vertices"] == (4,6)
    for t in (tuple(range(1,14)), (3,5,7,11,13,17,19,23,29,31,37,41,43)):
        actual = brute.density(graph, t, [[s] for s in sources], T=1, check_basic=True)
        other = brute.density(graph, [t[i] for i in perm], [[s] for s in sources], T=1)
        assert actual.coeff and actual.scaled(-1).same_as(other)
        currents = brute.currents(graph, t, [[s] for s in sources])
        assert currents[1][0]-currents[0][0] == sources[7]
    print("subdivided K3,4: odd swap (4,6); bare and both split-edge moments through order three vanish", flush=True)


def elementary_controls():
    parent = Graph(2, [(0,1)])
    for k in (2,4):
        graph = child(parent, 0, k)
        sources = [F(3),F(-3-k)]+[F(1)]*k
        for word in ((),(0,1),(4,2,2)):
            slots = tuple((e,0) for e in word)
            coeff, _ = integrate_paths(graph, find_paths(graph), sources, slots,
                                        lambda g,s,w: evaluate_bulk(g,s,H=1,T=1,word=w).coefficients)
            value = coeff.get("sqrtpi^%d"%k,0)*sp.pi**(k//2)
            assert value == kernel(graph,sources,word).as_sympy()
        print("independent series-parallel integrals:", k, "loops, bare and two marked words", flush=True)
    graph = child(parent,0,22)
    assert _check_admissible(graph,2)
    assert kernel(graph, [0,-22]+[1]*22).as_sympy() == -sp.pi**11/23
    print("22-loop kernel with 45 original edges: -pi^11/23", flush=True)


def six_loop_values():
    sources = (1,2,-1,3,-2,-4,2,-1)
    data = {}
    for name in ("prism","K33"):
        parent = core(name)
        rows = []
        for e in range(parent.ne):
            new = child(parent,e,2)
            answer = kernel(new,sources)
            assert answer.route == "integrated parallel paths"
            rows.append([str(answer.coefficients.get(label,0)) for label in ("sqrtpi^6","sqrtpi^10")])
        data[name] = rows
        print(name, "all nine six-loop attachment values (pi^3, pi^5):", rows, flush=True)
    assert data["prism"][0] == ["-142943/85050", "26659/181440"]
    assert data["K33"][0] == ["25610/567", "-3467/756"]
    return data


def trace():
    parent = core("prism")
    lam = [1,2,-1,3,-2,-3]
    # Recover the coefficient of h^2 from the full degree-six child values.
    totals = Counter()
    s = sp.Symbol("s")
    weights = [sp.prod((s-j)/sp.Rational(i-j) for j in range(7) if i != j).expand().coeff(s,2)
               for i in range(7)]
    for e, (_,b) in enumerate(parent.edges):
        graph = child(parent,e,2)
        for h, weight in enumerate(weights):
            sources = lam+[h,h]
            sources[b] -= 2*h
            for key, value in kernel(graph,sources).coefficients.items():
                totals[key] += F(weight)*value
    reference = kernel(parent,lam)
    for i in (4,8):
        assert totals[f"sqrtpi^{i+2}"] == -3*reference.coefficients[f"sqrtpi^{i}"]
    print("nine-edge trace:", dict(totals), "= -3 pi times the independent prism polynomial", flush=True)


if __name__ == "__main__":
    bipartite_cancellation()
    elementary_controls()
    original_cofactors("prism",0,[2,-1])
    original_cofactors("K33",0,[1,-1,2,-1])
    rows = six_loop_values()
    trace()
