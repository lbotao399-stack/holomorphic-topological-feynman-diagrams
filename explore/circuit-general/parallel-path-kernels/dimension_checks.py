"""Higher-dimensional path orientations, current words and a six-loop prism kernel."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, lcm, prod
import sys

from flint import fmpz_mat
import sympy as sp

from checks import core, ROOT
from higher_dimension import integrate
from scalar_replay import qscalar
from htk import brute
from htk.bulk_kernels import evaluate_bulk
from htk.graph import Graph
from htk.linalg import perm_sign
from htk.topological_polynomial import BulkPolynomial, rational
import gutil
import odd_three_point

sys.path.insert(0,str(ROOT/"explore/ht-families/verify"))
from dimension_raise import subdivide


def attach(parent,e,H,k):
    a,b = parent.edges[e]
    edges = list(parent.edges)
    for i in range(k):
        nodes = [a]+list(range(parent.nv+i*H,parent.nv+(i+1)*H))+[b]
        edges.extend(zip(nodes,nodes[1:]))
    return Graph(parent.nv+k*H,edges)


def series_parallel():
    for H,k in ((1,4),(2,2),(2,4),(3,2),(4,2)):
        g = attach(Graph(2,[(0,1)]),0,H,k)
        shifts = sp.symbols(f"s:{H}")
        # Nonorthogonal source vectors at higher dimension and a negative determinant.
        sources = [[[int(i == j)*(1+l) + int(j == i+1) for j in range(H)]
                    for i in range(H)] for l in range(k)]
        sources[0][0] = [-x for x in sources[0][0]]
        tail = tuple(range(1,H+1))
        midpoints = [row for path in sources for row in path]
        head = [-x-sum(row[mu] for row in midpoints) for mu,x in enumerate(tail)]
        def moment(word):
            return prod(tail[mu]+shifts[mu] for _,mu in word)
        for word in ((), ((0,0),(1,H-1)), ((2,0),(2,0),(g.ne-1,H-1))):
            actual = evaluate_bulk(g,[tail,head]+midpoints,H=H,T=1,word=word).as_sympy()
            formula = integrate(1,0,sources,word,shifts,moment)
            assert actual == formula, (H,k,word,formula,actual)
        print("single-edge parent H =",H,"added paths =",k,
              "three exact series-parallel comparisons",flush=True)


def gaussian_cofactor(graph,t,sources,e,extra):
    H = len(sources[0])
    y = brute.currents(graph,t,sources)
    C = graph.cycle_matrix()
    response = [row+[F(0)] for row in brute.response(graph,t)]
    cov = [[(row[u]-row[v])/(2*s) for (u,v),s in zip(graph.edges,t)] for row in response]
    @lru_cache(maxsize=None)
    def wick(slots):
        if not slots:
            return 1
        first, rest = slots[0],slots[1:]
        return sum(cov[first][j]*wick(rest[:i]+rest[i+1:]) for i,j in enumerate(rest))
    scales = [lcm(*(row[mu].denominator for row in y)) for mu in range(H)]
    hol = [[c*int(row[mu]*scales[mu]) for c,row in zip(cycle,y)] for mu in range(H) for cycle in C]
    cols = tuple(j for j in range(graph.ne) if j != e)
    value = F(0)
    for top in combinations(cols,graph.loops):
        determinant = int(fmpz_mat([[row[j] for j in top] for row in C]).det())
        if determinant:
            remaining = tuple(j for j in cols if j not in top)
            determinant *= int(fmpz_mat([[row[j] for j in remaining] for row in hol]).det())
            if determinant:
                parity = perm_sign([cols.index(j) for j in top+remaining])
                value += determinant*parity*wick(tuple(sorted(top+(e,)*extra)))
    U = brute.symanzik_U(graph,t)
    return brute.Density((-1)**e*value/(t[e]*U**H*prod(scales)**graph.loops),U)


def prism_data():
    graph = core("prism")
    cotree = tuple(graph.cotree())
    edge = 0
    assert edge not in cotree
    raised = subdivide(graph,cotree)
    lam = [1,2,-1,3,-2,-3]
    base = [[v,0] for v in lam[:-1]]+[[0,1] for _ in cotree]+[[lam[-1],-len(cotree)]]
    _,b = raised.edges[edge]
    base[b] = [v-2 for v in base[b]]
    sources = base+[[1,0],[0,1],[1,0],[0,1]]
    assert all(sum(col) == 0 for col in zip(*sources))
    return graph,cotree,edge,raised,lam,sources


def original():
    _,_,edge,raised,_,sources = prism_data()
    g = attach(raised,edge,2,2)
    a,b = raised.edges[edge]
    for seed in (1,2):
        t = [F(seed*i+3,(i+seed)%3+1) for i in range(1,g.ne+1)]
        added = [t[raised.ne+i:raised.ne+i+3] for i in (0,3)]
        totals = [t[edge]]+[sum(path) for path in added]
        R = 1/sum(1/length for length in totals)
        r = [R/length for length in totals]
        times = t[:raised.ne]
        times[edge] = R
        effective = [row.copy() for row in sources[:raised.nv]]
        for i,path in enumerate(added):
            for j in range(2):
                X = sum(path[:j+1])/sum(path)
                for mu,p in enumerate(sources[raised.nv+2*i+j]):
                    effective[a][mu] += (1-X)*p
                    effective[b][mu] += X*p
        marked = gaussian_cofactor(raised,times,effective,edge,2)
        jacobian = R**6/(r[0]**2*r[1]**4*r[2]**4)
        predicted = brute.Density(-R*r[0]*marked.coeff/jacobian,
                                  marked.radicand*r[1]*r[2]/r[0])
        # Omit an exterior edge on the uncompressed 19-edge graph.
        actual = gaussian_cofactor(g,t,sources,2,0)
        assert actual.coeff and actual.same_as(predicted)
    print("H = 2: two nonzero original 19-edge Gaussian cofactors agree",flush=True)


def beta_weights(degree,j):
    # For each three-segment path the first cumulative fraction X ranges
    # below the second one. At u=1-X this gives measure u du.
    s = sp.Symbol("s")
    moments = [sum(F(comb(d,k), (k+2)*(d-k+2)) for k in range(d+1))
               for d in range(degree+1)]
    result = []
    for i in range(degree+1):
        poly = sp.prod((s-jj)/sp.Rational(i-jj) for jj in range(degree+1) if i != jj)
        terms = sp.Poly(sp.diff(poly,s,j),s).terms()
        result.append(sum(F(c)*moments[h] for (h,),c in terms))
    return result


def scalar():
    g,selected,e,_,lam,_ = prism_data()
    a,b = g.edges[e]
    minor = int(fmpz_mat([[row[i] for i in selected] for row in g.cycle_matrix()]).det())
    bare,first = [],[]
    pole = F(9,2)
    for h in range(6):
        rows = lam.copy()
        rows[a] += h
        rows[b] -= h
        bp = BulkPolynomial(g,[[v] for v in rows],H=1,T=1,method="pfaffian")
        U,R = bp.U,bp.times[e]
        num = bp.numerator
        if num:
            assert (pole-bp.power).denominator == 1 and pole >= bp.power
            num *= U**int(pole-bp.power)
        bare.append(num)
        first.append(num*bp.current_numerators[e][0])
    zero = bp.context.constant(0)
    N = sum((qscalar(w)*v for w,v in zip(beta_weights(4,0),bare)),zero)
    derivative = sum((qscalar(w)*v for w,v in zip(beta_weights(5,1),first)),zero)
    RU = R*U.derivative(e)
    divergence = derivative+(U-RU)*N
    cotree = minor*prod(bp.times[i] for i in selected)
    lowered = -cotree*(U*N-qscalar(F(2,5))*divergence)
    radial = U*(R*N.derivative(e)+qscalar(F(7,2))*N)-qscalar(pole+1)*RU*N
    original = -qscalar(F(2,5))*cotree*(radial-divergence)
    assert lowered != original
    autos = gutil.edge_automorphisms(tuple(g.edges))
    @lru_cache(maxsize=131072)
    def representative(alpha):
        return gutil.orbit_rep(alpha,autos)
    @lru_cache(maxsize=None)
    def value(alpha):
        return odd_three_point.integrate("prism",alpha,pole+2)
    def integrate_num(num):
        grouped = Counter()
        for ex,c in num.terms():
            grouped[representative(tuple(int(x)+1 for x in ex))] += rational(c)
        out = [F(0),F(0)]
        count = 0
        for alpha,c in grouped.items():
            if c:
                count += 1
                for i,s in enumerate(value(alpha)):
                    out[i] += c*s
        return out,count
    after,n_after = integrate_num(lowered)
    before,n_before = integrate_num(original)
    assert after == before and all(after)
    print("prism cotree",selected,"minor",minor,"six-loop channels (pi^3, pi^5)",after,flush=True)
    print("two integrated polynomials at pole",pole+2,":",n_before,n_after,
          "orbits; union",value.cache_info().currsize,flush=True)
    # Reconstruct the lower-dimensional input of the general path evaluator.
    # The four cotree fractions are uniform. The second holomorphic current
    # is affine in them, so its constant term uses their four midpoints.
    second_source = [F(0)]*g.nv
    second_source[g.root] = -len(selected)
    for f in selected:
        for v in g.edges[f]:
            second_source[v] += F(1,2)
    second_response = BulkPolynomial(g,[[v] for v in second_source],H=1,T=1).current_numerators[e][0]
    s1,s2 = sp.symbols("s1 s2")
    def parent_polynomial(samples):
        values = []
        for num in samples:
            (v,w),_ = integrate_num(cotree*num)
            values.append(v*sp.pi**2+w*sp.pi**4)
        return sp.interpolate(list(enumerate(values)),s1)
    data = {(): parent_polynomial([U*f for f in bare[:5]]),
            ((e,0),): parent_polynomial(first),
            ((e,1),): (parent_polynomial([second_response*f for f in bare[:5]])
                       +s2*parent_polynomial([(U-RU)*f for f in bare[:5]]))}
    standard_sources = [[[1,0],[0,1]],[[1,0],[0,1]]]
    computed = integrate(g.ne+len(selected),e,standard_sources,(),(s1,s2),data.__getitem__)
    assert computed == after[0]*sp.pi**3+after[1]*sp.pi**5
    print("21 separate parent integrals reconstruct the shifted bare and both first currents;",
          "general dimension evaluator agrees",flush=True)
    return after


if __name__ == "__main__":
    series_parallel()
    original()
    assert scalar() == [F(-147157659599,141455160000), F(25974899,246343680)]
