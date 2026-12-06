"""Integrate the reduced marked density before integrating any radial derivative by parts."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod

from checks import core, child, kernel
from flint import fmpq
import sympy as sp
import cores
import gutil
import odd_three_point
from htk.topological_polynomial import BulkPolynomial, rational


def qscalar(x):
    x = F(x)
    return fmpq(x.numerator,x.denominator)


def integral_weights(degree, derivative, p, weighted):
    # Integrate each Lagrange polynomial successively in u_i=1-x_i.
    # weighted=True includes u_1 in the integration measure.
    s, u = sp.symbols("s u")
    out = []
    for i in range(degree+1):
        poly = sp.prod((s-j)/sp.Rational(i-j) for j in range(degree+1) if j != i)
        poly = sp.diff(poly,s,derivative)
        for v, source in enumerate(p):
            in_u = sp.Poly(poly.subs(s,s+source*u),u)
            poly = sum(c/(1+k+int(weighted and v == 0)) for (k,),c in in_u.terms())
        out.append(F(poly.subs(s,0)))
    return out


def integration(name, sources, k, currents=False):
    g = core(name)
    e = 0
    a,b = g.edges[e]
    p = sources[g.nv:]
    assert len(p) == k and sum(sources) == 0
    m = k//2
    base = list(sources[:g.nv])
    base[b] += sum(p)
    # The source degree of the bare four-loop density is four. Recover the
    # polynomial at a common pole even when an individual sample simplifies.
    bare, current = [], []
    q = F(9,2)
    for s in range(g.loops+m+int(currents)+1):
        rows = base.copy()
        rows[a] += s
        rows[b] -= s
        bp = BulkPolynomial(g, [[x] for x in rows], H=1, T=1, method="pfaffian")
        U, R = bp.U, bp.times[e]
        if bp.numerator:
            assert (q-bp.power).denominator == 1 and bp.power <= q
            bare.append(bp.numerator*U**int(q-bp.power))
        else:
            bare.append(bp.numerator)
        current.append(bp.current_numerators[e][0])
    scale = F((-1)**m*prod(p))/prod(F(3,2)+i for i in range(m))
    @lru_cache(maxsize=None)
    def reduced(ell, weighted):
        total = bp.context.constant(0)
        for j in range(m+1):
            degree = g.loops+ell+j
            weights = integral_weights(degree,j,p,weighted)
            num = sum((qscalar(w)*bare[i]*current[i]**(ell+j)
                       for i,w in enumerate(weights) if w), bp.context.constant(0))
            pole = q+ell+j
            for h in range(m-j):
                c = F(5,2)+ell+j+h
                num = U*(R*num.derivative(e)+qscalar(c)*num)-qscalar(pole)*R*U.derivative(e)*num
                pole += 1
            total += (-1)**j*comb(m,j)*num
        return qscalar(scale)*total

    autos = gutil.edge_automorphisms(tuple(g.edges))
    @lru_cache(maxsize=65536)
    def period(alpha,pole):
        return odd_three_point.integrate(name,alpha,pole)

    def integrate(num,pole):
        grouped = Counter()
        for ex, value in num.terms():
            alpha = tuple(int(x)+1 for x in ex)
            grouped[gutil.orbit_rep(alpha,autos)] += rational(value)
        result = [F(0),F(0)]
        count = 0
        for alpha, value in grouped.items():
            if value:
                count += 1
                for i, scalar in enumerate(period(alpha,pole)):
                    result[i] += value*scalar
        return tuple(result), count

    result, orbits = integrate(reduced(0,False),q+m)
    print(name, 4+k, "loops, bare:", result, "from", orbits, "scalar orbits", flush=True)
    graph = child(g,e,k)
    labels = ("sqrtpi^%d"%(4+k), "sqrtpi^%d"%(8+k))
    def compare(word, pair):
        original = kernel(graph,sources,word)
        assert tuple(original.coefficients.get(label,0) for label in labels) == pair
    compare((),result)
    if currents:
        flow = reduced(1,False)/int(2*m+3)
        first = flow - U*p[0]*reduced(0,True)
        second = flow + U*p[0]*(reduced(0,False)-reduced(0,True))
        left,lcount = integrate(first,q+m+1)
        right,rcount = integrate(second,q+m+1)
        assert tuple(y-x for x,y in zip(left,right)) == tuple(p[0]*x for x in result)
        compare((g.ne,),left)
        compare((g.ne+1,),right)
        print("two oriented first moments:", left, right, "from", lcount, rcount,
              "orbits; difference =", p[0], "times the bare kernel", flush=True)
    return result


if __name__ == "__main__":
    six = (1,2,-1,3,-2,-4,2,-1)
    assert integration("prism",six,2) == (F(-142943,85050), F(26659,181440))
    assert integration("K33",six,2,currents=True) == (F(25610,567), F(-3467,756))
    eight = (1,-1,0,1,0,-2,1,-1,2,-1)
    assert integration("K33",eight,4) == (F(-44936,37125), F(1823,14850))
