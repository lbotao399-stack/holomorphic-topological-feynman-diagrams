"""Exact moments of arbitrary finite words in original edge currents."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache,lru_cache
from math import comb,factorial as fact,prod
from pathlib import Path
from flint import fmpq
import json

import local
from local import FACE,two,polynomials
import single_currents
from currents import arm,chain,ZERO,ONE,SOURCES
from scalar import period


@cache
def cotrees(index):
    assert 383<=index<=385
    cores=two.geometry(index)[0]
    paths=two.GRAPHS[index]['chains']
    blocks=[arm(paths,(mark,),j) for j,mark in enumerate(two.layers(index))]
    blocks.extend(chain(e) for e in cores[2:])
    inputs={k:ZERO for k in two.TERMINALS}
    for (a,b),block in zip(cores,blocks,strict=True):
        inputs[a]+=block.offset
        inputs[b]+=block.total-block.offset
    assert not sum(inputs.values(),ZERO)
    assert all(not inputs[i] for i in (3,6))
    edges=[(a,b) for p in paths for a,b in zip(p,p[1:])]
    rows={}
    for v,flow in single_currents.tree_flows(cores,inputs):
        lifted={}
        for block,f in zip(blocks,flow,strict=True):
            block.lift(f-block.offset,lifted)
        assert len(lifted)==19
        row=tuple(lifted[e] if e in lifted else -lifted[e[::-1]] for e in edges)
        for j in range(14):
            balance=sum(((int(j==a)-int(j==b))*y for (a,b),y in zip(edges,row)),ZERO)
            assert balance==(SOURCES[j-10] if j>=10 else ZERO)
        rows[v]=row
    hits=Counter()
    single={}
    for v,row in rows.items():
        on=tuple(i for i in FACE if v[i])
        hits[len(on)]+=1
        if len(on)==1:
            i=on[0]
            if i in single:
                assert single[i]==row
            single[i]=row
    assert hits=={1:32,2:32,3:10,4:1} and set(single)==set(FACE)
    return edges,rows,single


@cache
def arm_moment(i,b,split,extra):
    x,s,u,m,n=extra
    p=i+1
    value=Q()
    for k in range(b+1):
        a=Q(fact(p)*fact(k+n),fact(p+k+n+1))
        if split:
            a+=Q((-1)**p*fact(p)*fact(m),fact(p+m+1))
        lead=fact(b-k+s)/prod(Q(3,2)+i+k+x+t for t in range(b-k+s+2))
        value+=comb(b,k)*a*lead/(p+k+m+n+2)
    start=Q(3,2) if split else Q(5,2)
    factor=Q(-1,8) if split else Q(3,8)
    return value*factor*prod((start+j)/(3+j) for j in range(u))


@lru_cache(16384)
def moment(index,key,mon,c,d):
    assert not any(mon[6:9]+mon[13:])
    left=mon[:3]+mon[9:11]
    right=mon[3:6]+mon[11:13]
    i,j,k=key
    result=Q()
    for l in range(k+1):
        for a in range(l+1):
            p=j-1+k-l
            h=(-1)**(k-a)*comb(k,l)*comb(l,a)
            result+=h*c**(p+2)*d**a*arm_moment(i+l,k-l,index==385,left)*arm_moment(p+a,l-a,index>383,right)
    return -result/8


def integrate(index,key,poly,c,d):
    return sum((Q(str(v))*moment(index,key,tuple(map(int,mon)),c,d) for mon,v in poly.terms()),Q())


@cache
def orbit(v):
    return min(tuple(v[j] for j in p) for p in two.automorphisms(383))


def add(v,u):
    return tuple(a+2*b for a,b in zip(v,u,strict=True))


def choices(v,queue):
    """Yield final indices and local polynomials via logarithmic partial integration."""
    if not queue:
        yield v,ONE
        return
    entry,*rest=queue
    single={}
    for u,a in entry.items():
        on=tuple(j for j in FACE if u[j])
        if len(on)==1:
            j=on[0]
            if j in single:
                assert a==single[j]
            single[j]=a
    for u,a in entry.items():
        b=a-sum((t for j,t in single.items() if u[j]),ZERO)
        if b:
            assert sum(u[j] for j in FACE)>=2
            for w,f in choices(add(v,u),rest):
                yield w,b*f
    n=sum(v)//4+2*len(rest)
    for j,t in single.items():
        if not t:
            continue
        for w,f in choices(v,rest):
            yield w,t*f*fmpq(v[j],n)
        for k,row in enumerate(rest):
            diff=rest.copy()
            diff[k]={u:(b if u[j] else ZERO) for u,b in row.items()}
            for w,f in choices(v,diff):
                yield w,t*f*fmpq(2,n)


def word(index,c,d,inputs):
    """Frame p0=(1,0), p1=(-1,1), p2=(c,d). Inputs are (edge, (a,b,c)) tests."""
    _,rows,_=cotrees(index)
    items=[]
    for slot,sources in inputs:
        assert len(sources)==3 and 0<=slot<19
        sub={13+j:fmpq(str(a)) for j,a in enumerate(sources)}
        items.append({u:r[slot].subs(sub) for u,r in rows.items()})
    total=[Q(0)]*3
    c,d=Q(c),Q(d)
    for v,terms in polynomials().items():
        for w,f in choices(v,items):
            val=sum(n*integrate(index,key,f,c,d) for key,n in terms.items())
            if val:
                for k,x in enumerate(period(orbit(w))):
                    total[k]+=x*val
    return total


def first_table():
    """Collect first shifts once for all nineteen edges in all three graphs."""
    _,rows,_=cotrees(383)
    good=[u for u in rows if sum(u[i] for i in FACE)>=2]
    table=defaultdict(lambda:[Q(0)]*3)
    for v,terms in polynomials().items():
        def update(key,weights):
            for mon,n in terms.items():
                vec=table[mon,key]
                for k,x in enumerate(weights):
                    vec[k]+=n*x
        plain=period(orbit(v))
        for j in FACE:
            update(j,[x*v[j]/13 for x in plain])
        for u in good:
            update(u,period(orbit(add(v,u))))
    return table


def first(index,table,c,d):
    edges,rows,single=cotrees(index)
    weights={}
    for u,r in rows.items():
        if sum(u[j] for j in FACE)>=2:
            weights[u]=[t-sum((single[j][k] for j in FACE if u[j]),ZERO) for k,t in enumerate(r)]
    weights.update(single)
    outputs=[]
    for p in ((1,-1,c),(0,1,d)):
        sub={13+j:t for j,t in enumerate(p)}
        cumul=defaultdict(lambda:ZERO)
        for (mon,key),vec in table.items():
            for e,b in enumerate(weights[key]):
                for k,x in enumerate(vec):
                    if x and b:
                        cumul[mon,e,k]+=b*fmpq(str(x))
        values=[[Q(0)]*3 for e in edges]
        for (mon,e,k),b in cumul.items():
            values[e][k]+=integrate(index,mon,b.subs(sub),c,d)
        bare=word(index,c,d,[])
        for v in range(14):
            source=(*p,-sum(p))[v-10] if v>=10 else 0
            for k in range(3):
                assert sum((int(a==v)-int(b==v))*vals[k] for (a,b),vals in zip(edges,values))==source*bare[k]
        outputs.append([list(map(str,r)) for r in values])
    return dict(edges=edges,first=outputs)


def run(c=2,d=3):
    table=first_table()
    cases={i:first(i,table,c,d) for i in range(383,386)}
    return dict(frame=[c,d],periods=period.cache_info().misses,graphs=cases)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
