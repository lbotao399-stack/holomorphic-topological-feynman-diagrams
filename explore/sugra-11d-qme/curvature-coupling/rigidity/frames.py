"""Determine the dimension of all strict five-field solutions by frame evaluations."""
from functools import lru_cache
from itertools import product, combinations
from math import gcd
from pathlib import Path
import json
import sys

from flint import fmpz_mat

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from completion import (one_potential, three_potentials, five_potentials_times_five,
                        bracket, lie_covector, raised_four_form, total, dot)


E = tuple(tuple(int(i==j) for j in range(5)) for i in range(5))
def momenta(n):
    return E[:n-1] + (tuple(-int(i<n-1) for i in range(5)),)


def labels(v,offset):
    if 5*(offset-v//2)+2*v-5 < 0:
        return
    for key in product(range(5), repeat=5):
        if any(key[j]==j for j in range(v)):
            continue
        if key[v:].count(4)-key[:v].count(4)==offset-v//2:
            yield key


def columns(offset):
    return {(v,k):j for j,(v,k) in enumerate(
            (v,k) for v in (4,2,0) for k in labels(v,offset))}


def known(cols):
    answer = []
    for v,k in cols:
        waves = list(zip(momenta(5),(E[i] for i in k)))
        f = {4:one_potential,2:three_potentials,0:five_potentials_times_five}[v]
        answer.append((5 if v else 1)*f(waves[:v],waves[v:]))
    return answer


@lru_cache(None)
def matrix(four):
    for b in reversed(E):
        R = four+(b,)
        m = fmpz_mat(R)
        d = int(m.det())
        if d:
            assert abs(d)==1
            inv = fmpz_mat([[int(x) for x in row] for row in m.inv().tolist()])
            assert m * inv == fmpz_mat(E)
            inv = inv.transpose()
            return d,R,tuple(tuple(map(int,row)) for row in inv.tolist())
    raise ArithmeticError('Dependent momenta')


def symbol(row,sign,v,waves,cols,offset):
    # The row acts on the unknown entries of the generic five-wave tensor.
    ps = tuple(w[0] for w in waves)
    assert not any(total(*ps))
    d,R,S = matrix(ps[:4])
    factors = []
    for j,(p,x) in enumerate(waves):
        coords = [dot(r,x) for r in (R if j<v else S)]
        if j<v:
            assert coords[j]==0
        factors.append([(a,f) for a,f in enumerate(coords) if f])
    for term in product(*factors):
        k = cols.get((v,tuple(x[0] for x in term)))
        if k is None:
            continue
        value = sign*d**(offset-v//2)
        for j,f in term:
            value *= f
        row[k] = row.get(k,0)+value


def structural(v,cols,offset):
    basis = [tuple(e for e in E if j>=v or e!=E[j]) for j in range(5)]
    for values in product(*basis):
        waves = list(zip(momenta(5),values))
        for j in range(4):
            if j==v-1:
                continue
            row = {}
            if (v,tuple(E.index(x) for x in values)) in cols:
                symbol(row,1,v,waves,cols,offset)
                swapped = waves.copy()
                swapped[j],swapped[j+1] = swapped[j+1],swapped[j]
                symbol(row,1 if j<v else -1,v,swapped,cols,offset)
                yield row
        if values[-1]==E[0]:
            row = {}
            p = waves[-1][0]
            symbol(row,1,v,waves[:-1]+[(p,p)],cols,offset)
            yield row


def ward(n,waves,cols,offset):
    v,f = waves[:n],waves[n:]
    row = {}
    for i,a in enumerate(v):
        other = v[:i]+v[i+1:]
        for j,b in enumerate(f):
            c = lie_covector(a,b)
            if any(c):
                merged = (total(a[0],b[0]),c)
                symbol(row,-(-1)**i,n-1,other+f[:j]+[merged]+f[j+1:],cols,offset)
    for i,j in combinations(range(n),2):
        b = bracket(v[i],v[j])
        if any(b[1]):
            other = [a for h,a in enumerate(v) if h not in (i,j)]
            symbol(row,(-1)**(i+j),n-1,[b]+other+f,cols,offset)
    for i,j in combinations(range(len(f)),2):
        p,c = f[i]
        q,h = f[j]
        x = raised_four_form([p,c,q,h])
        if any(x):
            other = [a for k,a in enumerate(f) if k not in (i,j)]
            symbol(row,1,n+1,[(total(p,q),x)]+v+other,cols,offset)
    return row


class Basis:
    def __init__(self,witness):
        self.pivots = {}
        self.witness = witness
        self.terms = 0
        self.selected = []

    def push(self,row,tag):
        row = {j:x for j,x in row.items() if x}
        if not row:
            return
        self.terms += 1
        assert sum(self.witness[j]*x for j,x in row.items())==0
        while row:
            j = min(row)
            d = gcd(*row.values())*(1 if row[j]>0 else -1)
            row = {k:x//d for k,x in row.items()}
            if j not in self.pivots:
                self.pivots[j] = row
                self.selected.append(tag)
                return
            old = self.pivots[j]
            a,b = old[j],row[j]
            row = {k:y for k in row.keys() | old.keys() if (y:=a*row.get(k,0)-b*old.get(k,0))}

    def size(self):
        return len(self.pivots)


def test(offset):
    cols = columns(offset)
    witness = known(cols) if offset==3 else [0]*len(cols)
    # A second invariant in the four-vector sector at zero coupling.
    double = {j for (v,k),j in cols.items() if offset==3 and v==4 and k[-1]==4
              and sorted(k[:4])==list(range(4)) and all(k[k[i]]==i for i in range(4))}
    assert len(double)==(3 if offset==3 else 0)
    basis = Basis(witness)
    log = {}
    for v in (4,2,0):
        t = basis.size()
        for j,row in enumerate(structural(v,cols,offset)):
            assert sum(row.get(h,0) for h in double)==0
            basis.push(row,(v,j))
        log[v] = dict(columns=len(list(labels(v,offset))),rank=basis.size()-t)
    start = basis.size()
    cut = len(basis.selected)
    if start<len(cols):
        for n in (5,3,1):
            t = basis.size()
            basis_list = [tuple(e for e in E if j>=n or e!=E[j]) for j in range(6)]
            for j,values in enumerate(product(*basis_list)):
                row = ward(n,list(zip(momenta(6),values)),cols,offset)
                if n==5:
                    assert sum(row.get(h,0) for h in double)==0
                basis.push(row,(n,j))
            log[n] = dict(tests=j+1,rank=basis.size()-t)
    assert basis.size()==len(cols)-int(offset==3)
    return dict(columns=len(cols),double_trace_support=len(double),structural_rank=start,rank=basis.size(),
                uneliminated=[(k,witness[j]) for k,j in cols.items() if j not in basis.pivots],
                constraints=log,selected=basis.selected[cut:],nonzero_rows=basis.terms)


def scalar_test():
    p,q,r,c,d = E
    s = tuple(-x for x in total(p,q,r))
    u = raised_four_form([r,c,s,d])
    assert not any(total(p,q,r,s)) and dot(total(r,s),u)==0
    # Two external transverse waves (p,q) and (q,p).
    three = [(p,q),(q,p),(total(r,s),u)]
    def cycle(i,j,k):
        return dot(three[j][0],three[i][1])*dot(three[k][0],three[j][1])*dot(three[i][0],three[k][1])
    value = cycle(0,1,2)
    assert abs(value)==1 and value==cycle(1,2,0)==-cycle(1,0,2)
    return dict(fused=u,cycle=value)


if __name__=='__main__':
    print(json.dumps(dict(scalar=scalar_test(),blocks={i:test(i) for i in range(2,6)}),indent=2))
