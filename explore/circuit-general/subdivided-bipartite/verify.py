"""Rebuild the full original-source polynomial and its integration controls."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
import json
from math import comb, factorial, prod

from flint import fmpq

from kernel import (CORE, CONTEXT, HERE, Graph, as_fraction, derivative_groups, integrate_moments,
                    local_terms, perm_sign, polynomial, reduced_moments, source_integrand,
                    terminal_wick, tree_pairs)
from htk import brute
from htk.bulk_kernels import evaluate_bulk


def subdivision(edges):
    middle = 1+max(max(e) for e in edges)
    start,end = edges[0]
    return Graph(middle+1,[(start,middle),(middle,end),*edges[1:]])


def independent_degrees():
    # The unmarked terminal pair is symmetric and the three unmarked stars alternate.
    return [d for d in product(range(6),repeat=6)
            if sum(d) == 5 and d[0] >= d[1] and d[3] < d[4] < d[5]]


def original_polynomial(rows):
    result = Counter()
    for ex, values in rows.items():
        for t1,t2 in sorted({ex[:2],ex[1::-1]}):
            for p in permutations(range(3)):
                stars = tuple(ex[3+i] for i in p)
                for k in range(ex[2]+1):
                    full = (t1,t2,ex[2]-k,*stars,k+1)
                    for channel, value in enumerate(values):
                        result[full,channel] += perm_sign(p)*F(comb(ex[2],k),k+1)*value
    return [[list(ex),("sqrtpi^6","sqrtpi^10")[i],str(c)]
            for (ex,i),c in sorted(result.items()) if c]


def at_source(terms, sources):
    assert len(sources)==8 and sum(sources)==0
    return tuple(sum(F(c)*prod(s**k for s,k in zip(sources[1:],ex))
                     for ex,j,c in terms if j == label) for label in ("sqrtpi^6","sqrtpi^10"))


def point_checks(degrees):
    graph = Graph(7,CORE)
    split = subdivision(CORE)
    original = (1,2,-1,2,1,-1,1,-5)
    points = []
    for seed in (1,3):
        times = tuple(F(i*seed+2,(i+seed)%4+1) for i in range(1,13))
        g = tuple(1/t for t in times)
        response = [row+[F(0)] for row in brute.response(graph,times)]
        flow = [[row[k]-row[0] for k in range(1,7)] for row in response]
        covariance = [[(row[a]-row[b])*h/2 for (a,b),h in zip(CORE,g)] for row in response]
        @lru_cache(maxsize=None)
        def wick(edges):
            if not edges:
                return F(1)
            first,*tail = edges
            return sum(covariance[first][e]*wick(tuple(tail[:i]+tail[i+1:]))
                       for i,e in enumerate(tail))
        variables = CONTEXT.gens()[4:]
        def linear(row):
            return sum((fmpq(c.numerator,c.denominator)*v for c,v in zip(row,variables)),CONTEXT.constant(0))
        currents = list(map(linear,flow))
        full = CONTEXT.constant(0)
        for top,sign in tree_pairs(CORE):
            hol = (currents[i] for i in range(1,12) if i not in top)
            weight = sign*wick(top)
            full += fmpq(weight.numerator,weight.denominator)*prod(hol)
        coefs = {tuple(map(int, ex[4:])):as_fraction(v) for ex,v in full.terms()}
        totals = [sum(g[i*4+j] for i in range(3)) for j in range(4)]
        s = [sum(g[((i+1)%3)*4+j]*g[((i+2)%3)*4+j]/totals[j] for j in range(4))
             for i in range(3)]
        adj_det = s[0]*s[1]+s[0]*s[2]+s[1]*s[2]
        @lru_cache(maxsize=None)
        def satellite(j,pattern,k):
            local = Counter()
            a = g[j::4]
            for (powers,ell,proj),v in local_terms(pattern,k).items():
                local[(0,)*4+proj] += v*prod(h**p for h,p in zip(a,powers))/totals[j]**ell
            return polynomial(local,(0,)*10)
        for d in degrees:
            combined = CONTEXT.constant(0)
            for top,sign in tree_pairs(CORE):
                term = CONTEXT.gen(8)**d[0]*CONTEXT.gen(9)**d[1]/(factorial(d[0])*factorial(d[1]))
                for j in range(4):
                    indices = [i*4+j for i in range(3)]
                    pattern = tuple(-1 if e == 0 else int(e not in top) for e in indices)
                    term *= satellite(j,pattern,d[2+j])
                combined += sign*term
            value = F(0)
            for ex,c in combined.terms():
                for marks,v in terminal_wick(tuple(map(int,ex[4:]))).items():
                    value += as_fraction(c)*v*prod(h**p for h,p in zip(s,marks))/adj_det**sum(marks)
            assert prod(g[1:])*value == coefs.get(d,0)
        x = F(seed,seed+2)
        effective = list(original[1:7])
        effective[2] += x*original[7]
        cofactor = sum(v*prod(h**p for h,p in zip(effective,ex)) for ex,v in coefs.items())
        segments = (x*times[0],(1-x)*times[0],*times[1:])
        density = brute.density(split,segments,[[v] for v in original],T=1,check_basic=True)
        assert density.radicand == brute.symanzik_U(graph,times)
        assert times[0]*density.coeff*density.radicand == original[7]*cofactor != 0
        points.append(dict(times=list(map(str,times)),fraction=str(x),scaled_cofactor=str(cofactor),
                           grounded_coeff=str(density.coeff),radicand=str(density.radicand)))
    return points


def wheel_checks():
    output = []
    for direct in (((0,1),(0,2)),((0,1),(1,2))):
        edges = tuple((i,j) for i in range(3) for j in (3,4))+direct
        graph = subdivision(edges)
        for lam in ((-3,1,0,0,0,2),(1,0,0,0,1,-2)):
            pair = [F(0),F(0)]
            axis = 1 if lam[1] else 4
            for k in range(4):
                d = [0]*4
                d[2], d[axis-1] = k, 3-k
                poly, shift = source_integrand(d,edges)
                values = integrate_moments(reduced_moments(derivative_groups(poly,shift)))
                for i,a in enumerate(values):
                    pair[i] += a*lam[axis]**(3-k)*F(lam[5]**(k+1),k+1)
            reference = evaluate_bulk(graph,[[x] for x in lam],H=1,T=1,route="periods")
            assert tuple(pair) == tuple(reference.coefficients.get(j,0) for j in ("sqrtpi^4","sqrtpi^8"))
            output.append(dict(direct=direct,sources=lam,channels=list(map(str,pair))))
    return output


def replay():
    degrees = independent_degrees()
    assert len(degrees) == 8 and len(tree_pairs(CORE)) == 108
    checks = dict(grounded=point_checks(degrees),wheels=wheel_checks(),coefficients=[])
    rows = {}
    for d in degrees:
        poly, shift = source_integrand(d)
        groups = derivative_groups(poly,shift)
        ordinary = reduced_moments(groups)
        raised = reduced_moments(groups,raise_dimension=True)
        value = integrate_moments(ordinary)
        assert value == integrate_moments(raised)
        rows[d] = value
        row = dict(degrees=d,channels=list(map(str,value)),terminal_monomials=len(poly),
                   wick_groups=len(groups),side_moments=(len(ordinary),len(raised)))
        checks["coefficients"].append(row)
        print(d, value, row["side_moments"], flush=True)
    terms = original_polynomial(rows)
    points = ((1,2,-1,2,1,-1,1,-5),(-4,1,0,2,-1,0,1,1),(-3,1,-1,1,0,1,2,-1))
    values = [at_source(terms,p) for p in points]
    assert values[0] == (0,0)
    determinant = values[1][0]*values[2][1]-values[2][0]*values[1][1]
    assert determinant
    checks.update(original_sources=points,original_channels=[list(map(str,row)) for row in values],
                  span_determinant=str(determinant))
    data = dict(edges=subdivision(CORE).edges,source_vertices=list(range(1,8)),bare_polynomial=terms)
    return {"bare.json":data,"checks.json":checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    options = parser.parse_args()
    for filename,data in replay().items():
        record = json.dumps(data,indent=2)+"\n"
        if options.write:
            (HERE/filename).write_text(record)
        elif (HERE/filename).read_text() != record:
            raise ArithmeticError(f"{filename} differs from the regenerated integrals")
