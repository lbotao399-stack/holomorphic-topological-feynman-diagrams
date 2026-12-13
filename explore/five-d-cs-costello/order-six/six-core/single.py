"""Exact moments on single two-level arms with the remaining tails on one chain."""
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import permutations
from math import comb
import json
import sys

import networkx as nx

from single_base import HERE,BASES,SPLIT,geometry,build,Q,require
from single_chart import examples,check_chart,frame
from original import P
from integrate import arm,shifted
import cores
import odd_three_point


@cache
def align(edges):
    for name,target in cores.FAMILIES.items():
        slots = {frozenset(e):j for j,e in enumerate(edges)}
        maps = tuple(sorted(tuple(slots[frozenset((a[i],a[j]))] for i,j in target)
                for a in nx.isomorphism.GraphMatcher(nx.Graph(target),nx.Graph(edges)).isomorphisms_iter()))
        if maps:
            return name,maps
    raise ArithmeticError('Terminal is neither the prism nor K33')


@cache
def period(name,alpha,q):
    return odd_three_point.integrate(name,alpha,q)


def scalar_sums(index,U,q,polys,edges,extra):
    level = Q(2*q+1,2)
    name,maps = align(edges)
    digest = sha256()
    assert len(U)==(81 if name=='K33' else 75)
    vectors,orbits = {},set()
    result = {}
    for label,poly in sorted(polys.items()):
        row = Counter()
        for p,c in poly.terms():
            powers = tuple(int(x)+1+e for x,e in zip(p,extra,strict=True))
            require(sum(powers)==4*level and 0<min(powers)<=max(powers)<level,('Powers',powers))
            digest.update((str((label,powers,int(c)))+'\n').encode())
            if powers not in vectors:
                vectors[powers]=min(tuple(powers[i] for i in h) for h in maps)
            alpha = vectors[powers]
            row[alpha] += int(c)
            orbits.add(alpha)
        result[label] = tuple(sum(c*period(name,a,level)[j] for a,c in row.items()) for j in (0,1))
    check = dict(index=index,core=name,edges=edges,pole=str(level),terms=sum(map(len,polys.values())),
                 terms_sha256=digest.hexdigest(),scalar_powers=len(vectors),scalar_orbits=len(orbits))
    return result,check


def complete(index,result,info,checks):
    polynomial = {}
    for (i,j,k),v in sorted(result.items()):
        if v:
            require(0<=i and 0<=j and i+j<=4,'Source polynomial powers')
            polynomial.setdefault((i,j),[Q(0),Q(0)])[k] = v
    values = {}
    for perm in permutations(range(4)):
        b,c,d = frame([P[i] for i in perm])
        key = ''.join(map(str,perm))
        values[key] = [str(sum(b**(6-i-j)*c**i*d**j*v[h] for (i,j),v in polynomial.items()))
                       for h in (0,1)]
    return dict(info,index=index,polynomial=[[i,j,*map(str,v)] for (i,j),v in sorted(polynomial.items())],
                values=values,grounded=checks)


def calculate():
    data = {}
    for base in BASES:
        formula = build(base)
        sums,info = scalar_sums(base,*formula,geometry(base)[0],(1,2,0,0,0,0,0,0,0))
        for index in (base,SPLIT[base]):
            checks = [check_chart(index,formula,v) for v in examples()]
            sign, = {c['sign'] for c in checks}
            result = Counter()
            for (a,b,m),values in sums.items():
                for j in range(m+1):
                    for l in range(m-j+1):
                        factor = Q(sign*(-1)**(m-l)*comb(m,j)*comb(m-j,l),8)
                        factor *= arm(2,a+m-j-1,j,index!=base)[0][1]*shifted(b+j+l,m-j-l,False)
                        for h,v in enumerate(values):
                            result[1+b+j,l,h] += factor*v
            data[str(index)] = complete(index,result,info,checks)
            print(index,info['scalar_orbits'],data[str(index)]['polynomial'],file=sys.stderr,flush=True)
    return data


if __name__=='__main__':
    print(json.dumps(calculate(),indent=2))
