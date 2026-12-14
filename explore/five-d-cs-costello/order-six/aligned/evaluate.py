"""Sixth-order contribution on all three aligned prisms, including full colour tests."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,permutations
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
IDS=range(383,386)
RANKS=(0,2,4,6)
ORD=((1,0),(0,1),(1,1),(-2,-2))
PAIR=((1,0),(-1,0),(0,1),(0,-1))


def read(name):
    return json.loads((HERE.parent/(name+'.json')).read_text())


def certified():
    def atan(k,n):
        return sum(Q((-1)**j,k**(2*j+1)*(2*j+1)) for j in range(n))
    return tuple(16*atan(5,m)-4*atan(239,m+1) for m in (28,29))


LO,HI=certified()


def bounds(vec):
    return (sum(f(c*LO**(2*k),c*HI**(2*k)) for k,c in enumerate(vec)) for f in (min,max))


def labels():
    return {tuple(v):tuple(Q(dict(z).get(i,0)) for i in (1,3,5))
            for v,z in map(json.loads,(HERE/'wheel.jsonl').read_bytes().splitlines())}


def collect(data,scalar):
    graph={}
    for i in IDS:
        terms=[]
        for k,(a,b) in enumerate(data['basis']):
            val=[sum(Q(r[i-382][k])*scalar[tuple(r[0])][j] for r in data['rows']) for j in range(3)]
            if any(val):
                terms.append([a,b,*map(str,val)])
        graph[i]=terms
    return graph


def geometric(terms,p,base):
    def cross(i,j):
        a,b=base[p[i]]
        c,d=base[p[j]]
        return a*d-b*c
    return [sum(Q(v[k])*cross(0,1)**(6-a-b)*cross(3,2)**a*cross(0,2)**b for a,b,*v in terms)
            for k in range(3)]


def direct(graph):
    colors=read('census/six_loop_colors')
    census=read('census/graphs_10')
    old=Counter()
    pair=Counter()
    original={}
    for i in IDS:
        values={}
        for p in permutations(range(4)):
            sign=(-1)**sum(x>y for x,y in combinations(p,2))
            w=Counter()
            for term in colors[i]['bare']:
                words=term['trace']
                if all((p[u]+len(words))%4==p[v] for t in words for u,v in zip(t,t[1:]+t[:1])):
                    for j,n in term['rank_coefficients']:
                        w[j]+=Q(n*sign,census[i]['aut'])
            a=geometric(graph[i],p,ORD)
            b=geometric(graph[i],p,PAIR)
            values[''.join(map(str,p))]=list(map(str,a))
            for d in w:
                for k in range(3):
                    if d in RANKS:
                        old[d,k]+=w[d]*a[k]/64
                    pair[d,k]+=w[d]*b[k]/2
        original[i]=values
    return old,pair,original


def add(left,right):
    return [x+Q(y) for x,y in zip(left,right,strict=True)]


def show(table,ranks):
    return {d:[str(table[d,k]) for k in range(3)] for d in ranks}


def verify():
    data=read('six-core/two')['383']
    scalar=labels()
    assert len(scalar)==len(data['rows'])==405
    assert all(next(bounds(v))>0 for v in scalar.values())
    graph=collect(data,scalar)
    old,pair,original=direct(graph)
    for n,d in enumerate(RANKS):
        for k in range(3):
            assert old[d,k]==sum(Q(r[-1][n])*scalar[tuple(r[0])][k] for r in data['rows'])/64
        assert list(bounds([old[d,k] for k in range(3)]))[1]<0
    shifted=Counter(pair)
    for k in range(3):
        assert pair[1,k]==-pair[0,k]
        shifted[2,k]-=Q(13,6)*pair[0,k]+pair[3,k]+20*pair[5,k]
    mixed=read('paired/contacts')
    shift=read('paired-extra/shift')
    pending=list(map(json.loads,(HERE.parent/'paired-extra/smaller.jsonl').read_bytes().splitlines()))
    for rows,contacts,totals,ranks in ((mixed['mixed_modes'],mixed,pair,RANKS),
                                       (pending,shift,shifted,RANKS[1:])):
        for d in ranks:
            for k in range(3):
                v=sum(Q(dict(t).get(d,0))*geometric(graph[i],p,PAIR)[k] for i,p,t in rows if i in IDS)
                assert v==totals[d,k]
                assert v==sum(Q(dict(t).get(d,0))*scalar[tuple(u)][k] for u,t in contacts['mixed']['383'])
    advanced={d:list(map(str,add([shifted[d,k] for k in range(3)],shift['finite'][str(d)])))
              for d in RANKS[1:]}
    planar=read('planar/detector')
    for k in range(3):
        assert pair[6,k]==sum(Q(t)*scalar[tuple(u)][k] for u,t in planar['mixed']['rows'])
    assert advanced[6]==list(map(str,add([pair[6,k] for k in range(3)],planar['finite'])))
    plain=[row for row in pending if row[0] not in IDS]
    assert len(plain)==8975 and len({r[0] for r in plain})==3968
    return dict(polynomial=graph,original_values=original,original_divided_by_64=show(old,RANKS),
                paired_divided_by_two=show(pair,range(7)),shifted_increment=show(shifted,RANKS[1:]),
                shifted_finite=advanced,remaining=len(plain),remaining_graphs=len({r[0] for r in plain}),
                full_i6_computed=False)


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
