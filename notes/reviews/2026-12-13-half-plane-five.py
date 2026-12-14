"""Physical four-cycle lattice versus the auxiliary half-cone chain at order five."""

from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations,permutations
from math import gcd,lcm
from pathlib import Path
from runpy import run_path
import json
import sys

HERE=Path(__file__).resolve().parent
old=run_path(str(HERE/'2026-12-13-half-plane.py'))
SRC=old['SRC']/'fifth'
sys.path.insert(0,str(SRC))
from graph import queries

det,decode,orbit,parts,parity=[old[n] for n in ('det','decode','orbit','parts','parity')]


def bits(mask):
    while mask:
        v=mask&-mask
        yield v.bit_length()-1
        mask ^= v


def rank(rows):
    base={}
    for v in rows:
        while v:
            j=v&-v
            if j not in base:
                base[j]=v
                break
            v ^= base[j]
    return len(base)


def split(rays,d):
    if len(rays)==d:
        yield tuple(rays)
        return
    u=rays[0]
    faces={tuple(v for v in rays if not (v>>i)&1) for i in bits(u)}
    for f in faces:
        if rank(f)!=d-1:
            continue
        for rest in split(f,d-1):
            yield (u,)+rest


def forest(E,ground):
    # Build a reversed tree. The omitted edges give GF(2) generators.
    labels=[0 if ground and j==1 else j for j in range(7)]
    T=[]
    for e in reversed(range(10)):
        a,b=(labels[i] for i in E[e])
        if a!=b:
            labels=[a if k==b else k for k in labels]
            T.append(e)
    assert len(T)==6-ground and len(set(labels))==1
    W=tuple(j for j in range(10) if j not in T)
    return tuple(T),W


def path(E,T,u,v):
    seen={u:(0,0)}
    pending=[u]
    while pending:
        t=pending.pop()
        if t==v:
            return seen[t]
        m,n=seen[t]
        for k in T:
            a,b=E[k]
            if a==t and b not in seen:
                seen[b]=(m|(1<<k),n)
                pending.append(b)
            if b==t and a not in seen:
                seen[a]=(m|(1<<k),n|(1<<k))
                pending.append(a)
    raise AssertionError


def cycles(E):
    T,W=forest(E,False)
    span=[0]
    for k in W:
        m,n=path(E,T,*E[k])
        c=m|(1<<k)
        span += [v^c for v in span]
    assert len(set(span))==16
    simple=[v for v in span[1:] if not any(v!=w and v&w==w for w in span[1:])]
    simple.sort(key=lambda v:tuple(bits(v)))
    # Block signs from overlap of simple cycles. Bridges are absent.
    blocks=[]
    used=0
    for c in simple:
        touched=[b for b in blocks if c&b]
        blocks=[b for b in blocks if b not in touched]+[c|sum(touched)]
        used|=c
    dims=[rank([c for c in simple if c&b]) for b in blocks]
    assert sum(dims)==4
    out=defaultdict(list)
    for c in simple:
        # List signs on precisely the active edges, fixing one cycle at a time.
        e=next(bits(c))
        _,neg=path(E,tuple(bits(c^(1<<e))),E[e][1],E[e][0])
        other=used^c
        u=other
        while True:
            out[u|neg].append(c)
            out[u|(c^neg)].append(c)
            if not u:
                break
            u=(u-1)&other
    return out,path(E,T,1,0),tuple(sorted(dims))


@lru_cache(None)
def sign5(rows):
    a=det(rows)
    assert abs(a)==1
    return a


def check_boundary(k):
    g=decode(k)
    E=[(i,j) for i,p in enumerate(g,2) for j in p]
    T,W=forest(E,True)
    B=[[int(E[e][0]==i)-int(E[e][1]==i) for i in range(2,7)] for e in T]
    s=2*det(B)*parity(T+W)
    assert abs(s)==2
    def signed(mask,neg):
        return tuple(((mask>>j)&1)*(1-2*((neg>>j)&1)) for j in W)
    expected=Counter()
    order,(p,d),dims=cycles(E)
    odd=any(x%2 for x in dims)
    n=0
    for negative,rays in order.items():
        if rank(rays)<4:
            continue
        for simplex in split(rays,4):
            c=tuple(sorted(simplex))
            rows=(signed(p,d),)+tuple(signed(v,negative) for v in c)
            expected[c]+=s*sign5(rows)
            n+=1
    actual=Counter()
    for sig,w in queries(g).items():
        for j in range(5):
            actual[sig[:j]+sig[j+1:]]+=(-1)**j*w
    assert actual==expected,(k,actual,expected)
    size=sum(bool(v) for v in expected.values())
    if odd:
        assert size==0
    else:
        assert size>0 and set(map(abs,expected.values()))=={2**(len(dims)+1)}
    totals = Counter(simplices=n,odd_block=int(odd),cancelled=int(not size),survivors=size)
    totals['ranks_'+'_'.join(map(str,dims))]=1
    return totals


def lattice():
    # Independent pi bracket. Quadratic rate is unnecessary here.
    def pi(n):
        return 4*sum(F((-1)**k,(2*k+1)*t**(2*k+1)) for t in (2,3) for k in range(n))
    lo,hi=pi(24),pi(25)
    e=25*F(old['error_bound']()[-1],10**24)
    out={}
    worst=F(0)
    for row in (SRC/'volumes.txt').read_text().splitlines():
        n,k,L,v=row.split()
        m=sum(i not in '01' for i in k)
        assert n=='5' and k not in out
        vals=[-180*(F(int(v),2**84)+s*int(L)*e)/p**4 for s in (1,-1) for p in (lo,hi)]
        j=round(vals[0])
        worst=max(worst,max(abs(t-j) for t in vals))
        out[k]=F(j,11520*2**m)
    assert worst<F(1,100)
    return out


def bridge(k):
    edges=[(i,j if j>=2 else 0) for i,pair in enumerate(decode(k),2) for j in pair]
    for mask in range(1,32):
        V={v+2 for v in bits(mask)}
        if sum((u in V)!=(v in V) for u,v in edges)==1:
            return True
    return False


def audit():
    old_values={}
    prev=json.loads((SRC.parent/'weights.json').read_text())
    for k,w in prev['weights'].items():
        for h,s in orbit(k):
            old_values[h]=s*F(w['raw'])
    values=lattice()
    record=json.loads((SRC/'weights.json').read_text())
    check=Counter()
    counts=Counter()
    per_m=[Counter() for _ in range(5)]
    unit=[0]*5
    for k,w in record['weights'].items():
        choices=list(orbit(k))
        assert k==min(h for h,s in choices)
        if (k,-1) in choices:
            value=F(0)
            method='odd stabilizer'
        elif '0' not in k or '1' not in k:
            value=F(0)
            method='scale'
        elif parts(k):
            x,y=parts(k)
            value=old_values[x]*old_values[y]
            method='product'
        else:
            value=values.pop(k)
            if bridge(k):
                assert not value
                method='bridge'
            else:
                method='integral'
                check+=check_boundary(k)
                l=sum(x not in '01' for x in k)-4
                per_m[l].update(direct=1,nonzero=int(bool(value)))
                assert 46080%value.denominator==0
                unit[l]=gcd(unit[l],int(46080*value))
        assert value==F(w['raw']) and method==w['method']
        labels={h for h,s in choices}
        assert len(labels)==w['orbit']
        counts.update(ordered=32*len(labels),nonzero_ordered=32*len(labels)*bool(value))
        coeff={}
        for subset in (choices[::2],choices[1::2]):
            a,s=min(subset)
            if value:
                coeff[a]=str(value*s*32*len({v for v,t in subset})/120)
        assert coeff==w.get('coefficients',{})
    assert not values and unit==[1]*5
    return dict(orders=dict(counts),groups=[dict(unit='1/46080',**row) for row in per_m],
                boundary=dict(check))


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
