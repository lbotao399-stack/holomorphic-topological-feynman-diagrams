"""Aligned mixed prism at q=13/2. Keys give physical powers of pi."""
from collections import Counter
from functools import cache
from math import comb, factorial as fact, prod
from pathlib import Path
import json

from flint import fmpq as Q, fmpq_poly as Poly

HERE=Path(__file__).resolve().parent
X=Poly([0,1])
ONE=Poly([1])
LAMBDA=Q(11,2)
M=2*X*prod(X*X-Q(j*j,4) for j in range(1,11,2))/fact(11)


@cache
def gamma(t):
    """Gamma(t/2) with sqrt(pi) removed for odd t."""
    if t==-1:
        return Q(-2)
    assert t>0
    n=t//2
    return Q(fact(2*n),4**n*fact(n)) if t%2 else Q(fact(n-1))


def aligned(v):
    assert sum(v)==52 and min(v)>0 and max(v)<13
    a,b,c,d,e,f,g,h,i=v
    rim=(a,26-a-c-h,26-b-e-i,b)
    hub=(d,c,26-c-i-d-g,i)
    assert all(x%2 for x in rim) and all(x%2==0 for x in hub)
    j=(a+b+d+f-26)//2
    assert sum(hub)+sum(rim)==52+2*j and j>=0
    assert all(-1<=x<=11 for x in rim)
    return rim,hub,j


def shifts(rim,hub,h,j):
    c=[]
    v=0
    for i in range(4):
        v+=13-hub[i]-(rim[i]+rim[i-1])//2
        v+=h+j if i==0 else h-j if i==2 else 0
        c.append(v)
    assert v==0
    return tuple(c)


def margin(rim,c):
    # Lowest radial decay on each of the 14 proper cuts, at angular degree zero.
    return min(sum((c[i]-c[i-1]) for i in range(4) if mask>>i&1)*2+
               sum(rim[i] for i in range(4) if (mask>>i^mask>>((i+1)%4))&1)
               for mask in range(1,15))


def combine(dst,key,num,den):
    if key in dst:
        a,b=dst[key]
        num,den=a*den+num*b,b*den
    g=num.gcd(den)
    dst[key]=num//g,den//g


@cache
def transfers(h):
    if not h:
        return {(0,0):(ONE,ONE)}
    terms={}
    for (delta,j),(a,b) in transfers(h-1).items():
        s=X+delta
        for sign in (1,-1):
            combine(terms,(delta,j+sign),a,b)
            combine(terms,(delta+sign,j),-a*(s+sign*LAMBDA),b*s)
    assert len(terms)==(h+1)**2
    return terms


@cache
def parts(nodes):
    counts=Counter(nodes)
    terms=[]
    for node,k in counts.items():
        oth=prod(((X+node-j)**m for j,m in counts.items() if j!=node),start=ONE)
        inv=[]
        for i in range(k):
            c=(Q(int(i==0))-sum(inv[t]*oth[i-t] for t in range(i)))/oth[0]
            inv.append(c)
            if c:
                terms.append((node,k-i,c))
    return terms


@cache
def radial(left,right):
    count=len(left)
    assert len(right)==count
    poles=Counter()
    for i,k,a in parts(left):
        for j,t,b in parts(right):
            poles[i-j,k+t-1]+=(-1)**(count+t)*comb(k+t-2,k-1)*a*b
    needed=Counter()
    for (node,m),v in poles.items():
        if v:
            needed[node]=max(needed[node],m)
    den=prod((X-node)**m for node,m in needed.items())
    num=sum((den//((X-node)**m))*v for (node,m),v in poles.items() if v)
    assert num.degree()<=den.degree()+1-2*count
    return num,den


def spectral(rim,hub,h):
    ds=[(11-b)//2 for b in rim]
    for j in {-h,h}:
        assert margin(rim,shifts(rim,hub,h,j))>0
    assert sum(ds)+(h>0)>=3
    out={}
    for (delta,j),(a,b) in transfers(h).items():
        left,right=[],[]
        for i,(center,d) in enumerate(zip(shifts(rim,hub,h,j),ds)):
            shift=delta if i>=2 else 0
            left.extend(range(center-d-shift,center+d-shift+1,2))
            right.extend(range(center-d+shift,center+d+shift+1,2))
        low=min(left+right)
        assert all((t-low)%2==0 for t in left+right)
        l,r=[tuple(sorted((t-low)//2 for t in col)) for col in (left,right)]
        u,v=radial(l,r)
        combine(out,0,a*u,b*v)
    u,v=out[0]
    u*=M
    g=u.gcd(v)
    u,v=u//g,v//g
    assert u.degree()+2<=v.degree()
    assert u(-X)*v==u*v(-X)
    assert all(u(Q(i,2))==0 for i in range(1,11,2))
    return u,v


@cache
def bernoulli(i):
    return Q(1) if i==0 else -sum(comb(i+1,k)*bernoulli(k) for k in range(i))/(i+1)


@cache
def initial(j,k):
    # Signed difference from the series starting at 1/2.
    n=5-j
    return (-sum(Q(2,2*t+1)**k for t in range(n)) if n>=0
            else sum(Q(2,2*t+1)**k for t in range(n,0)))


def sum_series(num,den):
    result=Counter()
    total=0
    coeff=Counter()
    for node,power in den.roots():
        total+=power
        j=int(node)
        assert j==node and power<=7
        factor=(den//((X-j)**power))(X+j)
        top=num(X+j)
        a=[]
        for t in range(power):
            v=(top[t]-sum(a[l]*factor[t-l] for l in range(t)))/factor[0]
            a.append(v)
            k=power-t
            coeff[k]+=v
            result[-1]+=v*initial(j,k)
    assert total==den.degree()
    for k,v in coeff.items():
        if v:
            assert k%2==0
            zeta=(-1)**(k//2+1)*2**(k-1)*bernoulli(k)/fact(k)
            result[k-1]+=v*zeta*(2**k-1)
    assert result[-1]==0 and not any(v for k,v in result.items() if k not in (1,3,5))
    return {k:v for k,v in sorted(result.items()) if v}


def scalar(v):
    rim,hub,h=aligned(v)
    factor=prod(map(gamma,v))*prod(Q(fact((11-b)//2))/gamma(b) for b in rim)
    return {k:a*factor for k,a in sum_series(*spectral(rim,hub,h)).items()}


def rows():
    return json.loads((HERE.parent/'six-core/two.json').read_text())['383']['rows']


def run():
    for v,*_ in rows():
        print(json.dumps([v,[[k,str(x)] for k,x in scalar(v).items()]],separators=(',',':')))


if __name__=='__main__':
    run()
