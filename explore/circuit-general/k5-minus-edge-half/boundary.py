"""Three exact global half-pole boundary identities on K5-e and K5."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod

from check import DUAL
from halfq import gamma
from odd_three_point import _position_integral

K5 = tuple(combinations(range(5), 2))


def nullity(edges):
    p = list(range(5))
    def root(i):
        while p[i] != i:
            i = p[i]
        return i
    h = 0
    for i,j in edges:
        i,j = root(i),root(j)
        if i == j:
            h += 1
        else:
            p[i] = j
    return h


def minimum_margin(edges, v, q):
    assert sum(v) == q*nullity(edges)
    return min(sum(v[i] for i in range(len(edges)) if bit >> i & 1)
               - q*nullity(edges[i] for i in range(len(edges)) if bit >> i & 1)
               for bit in range(1,(1 << len(edges))-1))


def contract(edges, alpha, at):
    keep, remove = edges[at]
    positions = [i for i in range(len(edges)) if i != at]
    lower = [tuple(sorted(keep if u == remove else u for u in edges[i])) for i in positions]
    return lower, tuple(alpha[i] for i in positions)


def parallel_reduce(edges, alpha, q):
    groups = {}
    for e,x in zip(edges,alpha):
        groups.setdefault(e,[]).append(x)
    result = {}
    fac = F(1)
    pairs = []
    for edge, values in groups.items():
        if len(values) == 1:
            result[edge] = values[0]
        else:
            assert len(values) == 2
            a,b = values
            factors = (gamma(q-a),gamma(q-b),gamma(2*q-a-b))
            assert factors[0][1]+factors[1][1]-factors[2][1] == 2
            rat = factors[0][0]*factors[1][0]/factors[2][0]
            fac *= rat
            result[edge] = a+b-q
            pairs.append((edge,(a,b),rat))
    return result,fac,pairs


def upper_terms(edges, b, at):
    size = len(edges)
    for tree in combinations(range(size), len({v for e in edges for v in e})-1):
        if at in tree or nullity(edges[i] for i in tree):
            continue
        C = tuple(i for i in range(size) if i not in tree)
        yield C, tuple(x+(i in C) for i,x in enumerate(b))


def cases():
    return (
       ('k5e_q5_2',DUAL,3,(F(1,2),1,1,0,1,1,1,1,1),F(3,2),1,2,(F(0),F(2)),(F(0),F(4,3)),40),
       ('k5_q5_2',K5,0,(0,1,1,1,1,1,1,1,1,1),F(3,2),0,3,(F(0),F(2)),(F(0),F(4,3)),75),
       ('k5_q7_2',K5,0,(0,2,2,2,1,2,2,1,1,2),F(5,2),0,3,(F(2,3),F(0)),(F(2,15),F(0)),75),
    )


def verify(export=False):
    if export:
        print("case\tcotree_zero_based_edges\tupper_indices")
    for label,edges,at,b,q,center,pair_count,expect_core,expect_sum,term_count in cases():
        contracted, bl = contract(edges,b,at)
        lo = minimum_margin(contracted,bl,q)
        assert lo>0
        reduced,factor,pairs = parallel_reduce(contracted,bl,q)
        assert len(pairs)==pair_count
        assert factor == (F(1,2) if label=='k5_q7_2' else F(1))
        re,ra=zip(*reduced.items())
        assert minimum_margin(re,ra,q)>0
        terminals = sorted({u for e in re for u in e}-{center})
        stars=(tuple(q-reduced[tuple(sorted((center,t)))] for t in terminals),)
        direct=tuple(q-reduced[e] for e in combinations(terminals,2))
        value = _position_integral(stars,direct,q)
        assert value==expect_core
        assert tuple(x*factor/q for x in value)==expect_sum
        terms=list(upper_terms(edges,b,at))
        assert len(terms)==term_count
        margin=min(minimum_margin(edges,a,q+1) for _,a in terms)
        assert margin>0
        if label=='k5e_q5_2':
            perms=[]
            for v in permutations(range(5)):
                rotated = tuple(tuple(sorted((v[i],v[j]))) for i,j in edges)
                if set(rotated)==set(edges):
                    perms.append(tuple(edges.index(e) for e in rotated))
            orbit=Counter(min(tuple(a[p] for p in perm) for perm in perms) for _,a in terms)
            assert len(orbit)==20 and set(orbit.values())=={2}
        if export:
            for C,a in terms:
                print(label,','.join(map(str,C)),','.join(map(str,a)),sep='\t')
        else:
            print(label,"parallel",[(edge,pair,str(x)) for edge,pair,x in pairs],
                  "core",tuple(map(str,value)),"extra pi exponent",pair_count)
            print("below minimum margin",lo,"terms",len(terms),"all strict above; minimum",margin,
                  "upper coefficient row",tuple(map(str,expect_sum)))


if __name__=="__main__":
    import sys
    verify("--tsv" in sys.argv)
