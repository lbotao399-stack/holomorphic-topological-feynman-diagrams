#!/usr/bin/env python3
"""Replay the K3,3+e nonpositive-star-defect period checks."""
from fractions import Fraction as F
from itertools import combinations
from math import prod

G = ((0, 1), (0, 3), (1, 3), (2, 3), (0, 4), (0, 5),
     (1, 4), (1, 5), (2, 4), (2, 5))
RIGHT = ((1, 2, 3), (4, 6, 8), (5, 7, 9))
LEFT = (3, 8, 9)
RED = ((0, 1), (0, 2), (1, 2)) + G[4:]
PRISM = ((0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5),
         (0, 3), (1, 4), (2, 5))
DUAL = (6, 7, 8, 0, 3, 1, 4, 2, 5)  # RED edge -> PRISM edge


def nullity(edges, ids):
    parent = {v: v for edge in edges for v in edge}
    def find(v):
        while v != parent[v]:
            v = parent[v]
        return v
    h = 0
    for i in ids:
        x, y = map(find, edges[i])
        if x == y:
            h += 1
        else:
            parent[x] = y
    return h


def cotrees(edges):
    v = len({n for e in edges for n in e})
    return [tuple(i for i in range(len(edges)) if i not in row)
            for row in combinations(range(len(edges)), v-1)
            if nullity(edges, row) == 0]


def kt(edges, t):
    return sum(prod(t[i] for i in row) for row in cotrees(edges))


def subgraphs(edges):
    return [(nullity(edges, ids), ids)
            for n in range(1, len(edges))
            for ids in combinations(range(len(edges)), n)]


SUB = subgraphs(G)
CYC = [(h, ids) for h, ids in SUB if h]


def margin(rows, a, q):
    return min(sum(a[i] for i in ids)-q*h for h, ids in rows)


def powers(n, s, maxa):
    if n == 0:
        if s == 0:
            yield ()
        return
    for k in range(max(1, s-(n-1)*maxa), min(maxa, s-n+1)+1):
        for seq in powers(n-1, s-k, maxa):
            yield (k,) + seq


def census(q):
    valid = right = left = overlap = strict = 0
    for a in powers(10, 5*q, q-1):
        if any(sum(a[i] for i in ids) <= q*h for h, ids in CYC):
            continue
        valid += 1
        r = min(sum(a[i] for i in star) for star in RIGHT)
        l = sum(a[i] for i in LEFT)
        right += r <= q
        left += l <= q
        overlap += r <= q and l <= q
        strict += min(r, l) < q
    print("q, convergent, right, left, overlap, union, strict:",
          q, valid, right, left, overlap, right+left-overlap, strict)
    return valid, right, left, overlap, strict


def graph_identities():
    for star in ((1, 2, 3), LEFT):
        centre = 3 if star == (1, 2, 3) else 2
        neigh = tuple(next(v for v in G[i] if v != centre) for i in star)
        keep = tuple(i for i in range(10) if i not in star)
        assert len(neigh) == 3
        new_edges = tuple(G[i] for i in keep) + tuple(combinations(neigh, 2))
        for k in range(1, 13):
            t = [F(k+2*i+1, k+i+2) for i in range(10)]
            a,b,c = [t[i] for i in star]
            z = a*b+a*c+b*c
            x,y,w = z/c,z/b,z/a  # wires (01),(02),(12) in neigh labels
            assert (x*y/(x+y+w), x*w/(x+y+w), y*w/(x+y+w)) == (a,b,c)
            n = [t[i] for i in keep] + [x,y,w]
            assert kt(new_edges,n) == (x+y+w)*kt(G,t)
            if centre == 3:
                d = n[0]
                merged_edges = new_edges[:-3] + new_edges[-2:]
                merged_t = [d*x/(d+x)] + n[1:-3]+n[-2:]
                assert set(merged_edges) == set(RED)
                assert kt(new_edges,n) == (d+x)*kt(merged_edges,merged_t)
            else:
                assert len(set(new_edges)) == 10
                assert set(new_edges) == set(combinations((0,1,3,4,5),2))
    # Independently verify the cubic transform and planar dual dictionary
    # via all tree complements, not at selected resistance values.
    red_ct = {frozenset(row) for row in cotrees(RED)}
    pr_ct = {frozenset(row) for row in cotrees(PRISM)}
    assert {frozenset(DUAL[i] for i in range(9) if i not in row)
            for row in red_ct} == pr_ct
    print("24 exact cotree evaluations and the full planar-dual cotree map passed")


def coefficients():
    rows = (
        ((1,1,2,1,1,2,1,1,2), (2,0,1), (2,1,1,1,2,2,1,1,2,2)),
        ((1,1,2,1,1,2,2,1,1), (0,1,2), (2,1,1,1,2,2,2,2,1,1)),
        ((1,1,2,1,2,1,1,1,2), (2,0,1), (2,1,1,1,2,1,1,2,2,2)),
    )
    for gamma,perm,original in rows:
        inferred = {}
        for (u,v), k in zip(RED, DUAL):
            u = perm[u] if u<3 else u
            v = perm[v] if v<3 else v
            inferred[tuple(sorted((u,v)))] = 3-gamma[k]
        assert tuple(inferred[e] for e in RED) == (1,2,2)+original[4:]
        assert margin(SUB, original, 3) == 1
        assert margin(subgraphs(RED), (1,2,2)+original[4:], 3) == 1
    # Imported analytic coefficients, verified here only for determinant
    # and matching of graph/insertion convention.
    A=(F(1,6), F(5,3), -F(5,3))
    B=(F(0), F(5,3), -F(5,3))
    C=(-F(1,6), F(1,2), F(0))
    det=sum(A[i]*(B[(i+1)%3]*C[(i+2)%3]-B[(i+2)%3]*C[(i+1)%3])
            for i in range(3))
    assert det == F(5,36)
    base = (2,1,1,1,1,1,2,2,2,2)
    slope = (1,0,0,1,0,0,1,1,0,1)
    assert margin(SUB, base, 3) == 1
    assert margin(SUB, slope, 1) == 0
    assert margin(SUB, (3,1,1,1,1,1,3,3,3,3), 4) == 1
    print("q=3 witnesses, determinant 5/36 and infinite/strict families passed")


from pathlib import Path
import sys
table=Path(sys.argv[1] if len(sys.argv)>1 else 'explore/circuit-general/cores/tables/prism_q7.json').read_text()

from itertools import permutations
from collections import defaultdict
import json
TAB={tuple(e):{k:F(v) for k,v in c.items()} for e,c in json.loads(table)['values']}
def aut(E):
 vs=sorted(set(sum(E,())))
 out=[]
 for p in permutations(vs):
  mp=dict(zip(vs,p))
  try:out.append(tuple(E.index(tuple(sorted((mp[a],mp[b])))) for a,b in E))
  except ValueError:pass
 return out
def rep(a,aut):
 return min(tuple(a[i] for i in p) for p in aut)
paut=aut(PRISM);gaut=aut(G)

from math import factorial,gcd,lcm
labels=((4,1,1,3,2,4,4,1,2,3),(4,1,2,2,3,3,3,3,2,2),(4,1,2,2,3,4,2,3,2,2))
def value(a,q=6):
 sig=sum(a[1:4])
 assert 0<sig<=q and q-sig<=1
 out=[F(0)]*3
 maps=[]
 for nu in ([(0,0,0)] if sig==q else [(1,0,0),(0,1,0),(0,0,1)]):
  aa=a[0];bb=sig-a[3]+nu[0]
  b=(aa+bb-q,sig-a[2]+nu[1],sig-a[1]+nu[2],*a[4:])
  assert min(b)>0 and margin(subgraphs(RED),b,q)>0
  x=[0]*9
  for j,v in zip(DUAL,b):x[j]=q-v
  p=rep(x,paut)
  w=F(factorial(q-1-aa)*factorial(q-1-bb),factorial(2*q-1-aa-bb))
  out=[z+w*TAB[p].get(k,0) for z,k in zip(out,('1','z3','z5'))]
  maps.append((b,p,w))
 return tuple(out),maps

X=(6,1,1,5,2,4,6,3,2,5);Y=(6,1,4,2,3,5,3,5,4,2);Z=(4,3,2,2,3,6,4,5,4,2);ZA=(5,2,3,2,3,5,3,5,4,3)
ls=[X,Y,Z,ZA]
items=list(map(lambda a:value(a,7),ls))
for a,(_,maps) in zip(ls,items):
 assert sum(a)==35 and sum(a[1:4])==7 and len(maps)==1
 b,p,w=maps[0]
 assert all(margin(subgraphs(e),z,7)==1 for e,z in ((G,a),(RED,b),(PRISM,p)))
coeff=[x[0] for x in items]
assert coeff==[(F(97,559872000),0,0),(F(4069,115473600),F(12017,119750400),F(-5,33264)),(F(-78937,14370048000),F(-79297,2694384000),F(59,1496880)),(F(-165313,2874009600),-F(6857,44906400),F(29,124740))]
assert coeff[2][2]-coeff[2][1]*coeff[1][2]/coeff[1][1]==-F(2714933,581612225040)
assert tuple(sum(w*v for w,v in zip((1653845605,111741672,73435887),row)) for row in zip(coeff[0],coeff[1],coeff[3]))==(0,0,F(5529,20))
P=((5,1,1,4,2,4,5,2,2,4),(5,1,3,2,3,4,3,4,3,2),(4,2,2,2,3,5,3,4,3,2))
for b,a in zip((*P,P[2]),ls):
 ct=tuple(i for i,(x,y) in enumerate(zip(b,a)) if y-x==1)
 assert len(ct)==5 and set(ct) in set(frozenset(u) for u in cotrees(G)) and all(y-x in (0,1) for x,y in zip(b,a))
print("q7 fixed positive-cone obstruction and adaptive witness passed")

