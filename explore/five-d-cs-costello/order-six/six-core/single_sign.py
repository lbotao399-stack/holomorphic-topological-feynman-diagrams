"""Orientation from integer cycle determinants and ordered resistance substitutions."""
import json
from collections import Counter
from itertools import permutations
from math import comb

from flint import fmpq_mat

import single_base as same
import single_mixed_base as mixed
from single_base import GRAPHS,Q,HERE,det,parity,require
from original import net_and_cycles


def orientations(index,geometry):
    edges,chords,_,_ = geometry(index)
    chains = GRAPHS[index]['chains']
    tail = {(p[0],p[-1]):tuple(p) for p in chains if p[0]>=2 and p[-1]>=2}
    pair = [tuple(p) for p in chains if (p[0],p[-1])==(0,9)]
    paths = [(2,8),(1,7),(8,1),(8,0),(9,1),*pair]+[tail[e] for e in edges[1:]]
    original = [(a,b) for p in chains for a,b in zip(p,p[1:])]
    # Radial column first, T0=1. Two negative layer determinants, each
    # preceded by moving a triple across eight terminal resistances.
    ordered = []
    selector = []
    for pos,p in enumerate(paths):
        ordered.append(pos)
        ordered.extend(15+v-10 for v in p[1:-1])
        selector.extend(frozenset(e) for e in zip(p,p[1:]))
    shuffle = [selector.index(frozenset(e)) for e in original]
    require(sorted(shuffle)==sorted(ordered)==list(range(19)),'Chain coverage')
    chart = parity(ordered)*parity(shuffle)
    selected = [paths[2],pair[0][:2]]
    selected += [paths[i+6][:2] if i else paths[0] for i in chords]
    _,C = net_and_cycles(tuple(original),14)
    sigma = det([[row[original.index(e)] if e in original else -row[original.index(e[::-1])]
                  for e in selected] for row in C])
    require(abs(sigma)==1,'Cycle basis')
    return chart,int(sigma)


def polynomial_exchange(pair,split):
    # Exchange p_0 and p_1. In the normalized source frame (c,d) -> (-c,d+c).
    residual = Counter()
    for a,b,x,y in pair:
        for n,z in enumerate((x,y)):
            residual[a,b,n] += Q(z)
            for h in range(b+1):
                residual[a+h,b-h,n] -= Q(z)*(-1)**a*comb(b,h)
    for a,b,x,y in split:
        for n,z in enumerate((x,y)):
            residual[a,b,n] += 3*Q(z)
    return not any(residual.values())


def verify():
    seen = set()
    for module,name in ((same,'single'),(mixed,'single_mixed')):
        data = json.loads((HERE/(name+'.json')).read_text())
        rows = []
        for i,j in module.SPLIT.items():
            seen.update((i,j))
            for n in (i,j):
                chart,sigma = orientations(n,module.geometry)
                sign, = {r['sign'] for r in data[str(n)]['grounded']}
                rows.append((n,chart,sigma,sign,sign*chart*sigma))
            require(polynomial_exchange(data[str(i)]['polynomial'],data[str(j)]['polynomial']),
                    ('Polynomial exchange',i,j))
            for p in permutations('0123'):
                key = ''.join(p)
                flip = ''.join((p[1],p[0],p[2],p[3]))
                a,b = data[str(i)]['values'],data[str(j)]['values']
                require(all(Q(u)-Q(v)==-3*Q(w) for u,v,w in zip(a[key],a[flip],b[key],strict=True)),
                        ('Split exchange',i,j,key))
        require({h[-1] for h in rows}==({1} if module is same else {-1}),'Sign')
        require(all(any(Q(r['density']) for r in row['grounded']) for row in data.values()),'Grounding')
        labels = [(2,0),(2,1),(2,2),(3,0),(3,1),(4,0)]
        matrix = []
        for row in data.values():
            coeff = {(a,b):(x,y) for a,b,x,y in row['polynomial']}
            require(set(coeff)<=set(labels),'Source powers')
            matrix.append([v for k in labels for v in coeff.get(k,('0','0'))])
        rank = fmpq_mat(matrix).rank()
        require(rank==(6 if module is same else 12),'Rational rank')
        print(name,len(rows),'orientations,',len(rows)//2,'polynomial exchanges,',
              len(rows)*12,'placements pass. Rational rank',rank)
    require(seen==set(range(11,55)),'Single-arm coverage')


if __name__=='__main__':
    verify()
