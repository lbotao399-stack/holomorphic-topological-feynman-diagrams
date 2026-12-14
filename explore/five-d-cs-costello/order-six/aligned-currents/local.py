"""Sharpness on fixed rational sources via first-path and entering currents."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,product
from math import comb,factorial as fact,prod
from pathlib import Path
import json
import sys

from flint import fmpq_mat

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'six-core'))
import two

FACE=(0,1,3,5)
CHOICES=((0,0),(1,0),(0,1))


@cache
def moment(i,b,split,a,f):
    p=i+1
    value=Q(0)
    for k in range(b+1):
        u=Q(fact(p)*fact(k+f),fact(p+k+f+1))
        if split:
            u+=Q((-1)**p*fact(p)*fact(a),fact(p+a+1))
        lead=fact(b-k)/prod(Q(3,2)+i+k+t for t in range(b-k+2))
        value+=comb(b,k)*u*lead/(p+k+a+f+2)
    value*=Q(-1,8) if split else Q(3,8)
    if a==f==0:
        assert value==two.moment(i,b,split)
    return value


@cache
def polynomials():
    _,q,parts=two.build(383,chart=two.geometry)
    assert q==6
    out=defaultdict(dict)
    for key,poly in parts.items():
        for powers,v in poly.terms():
            alpha=tuple(2*int(t)+(5 if i<2 else 2) for i,t in enumerate(powers))
            out[alpha][key]=int(v)
    assert len(out)==1499
    return dict(out)


def exponents():
    out=Counter()
    for v,z in polynomials().items():
        out[(sum(v[j] for j in FACE)-26)//2]+=len(z)
    assert sum(out.values())==3142 and min(out)==0
    return dict(sorted(out.items()))


@cache
def coefficient(index,key,left,right,c,d):
    i,j,k=key
    result=Q()
    for l in range(k+1):
        for a in range(l+1):
            p=j-1+k-l
            h=(-1)**(k-a)*comb(k,l)*comb(l,a)
            result+=h*c**(p+2)*d**a*moment(i+l,k-l,index==385,*left)*moment(p+a,l-a,index>383,*right)
    return -result/8


def chamber(c,d):
    from scalar import period
    table=defaultdict(lambda:[Q(0)]*3)
    aliases=set()
    for v,z in polynomials().items():
        key=min(tuple(v[i] for i in p) for p in two.automorphisms(383))
        aliases.add(key)
        vals=period(key)
        for mon,n in z.items():
            for j,t in enumerate(vals):
                table[mon][j]+=n*t
    return dict(table),len(aliases)


def vectors(index,c,d,table):
    out={}
    for l,r in product(CHOICES,repeat=2):
        key=''.join(map(str,l+r))
        out[key]=[sum(coefficient(index,mon,l,r,c,d)*v[k] for mon,v in table.items())
                  for k in range(3)]
    return out


def determinant(rows):
    for p in combinations(sorted(rows,key=lambda k:k.count('1')),3):
        m=fmpq_mat([list(map(str,rows[key])) for key in p])
        if m.det():
            return dict(keys=list(p),determinant=str(m.det()))


def run(c=2,d=3):
    out=exponents()
    table,n=chamber(c,d)
    bare=json.loads((HERE.parent/'aligned/evaluate.json').read_text())['polynomial']
    cases={}
    for i in range(383,386):
        values=vectors(i,c,d,table)
        check=[sum(Q(x[k])*c**a*d**b for a,b,*x in bare[str(i)]) for k in range(3)]
        assert check==values['0000']
        cases[i]=dict(vectors={k:list(map(str,v)) for k,v in values.items()},
                      minor=determinant(values))
    return dict(frame=[c,d],powers_before_moments=1499,diagonals=out,scalar_orbits=n,graphs=cases)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
