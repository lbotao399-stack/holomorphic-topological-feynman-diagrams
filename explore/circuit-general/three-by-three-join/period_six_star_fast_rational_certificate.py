#!/usr/bin/env python3
"""Exact dyadic convolution and certified tails for the bare star moments."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, lcm

@lru_cache(None)
def shuffle(a,b):
    if not a or not b: return {a+b:1}
    out=Counter()
    for x,c in shuffle(a[1:],b).items():out[a[0]+x]+=c
    for x,c in shuffle(a,b[1:]).items():out[b[0]+x]+=c
    return dict(out)

def tables(m,L,D):
    @lru_cache(None)
    def harmonic(s):
        # D**sum(s) times H_n(s), with strictly descending indices.
        if not s:return [1]*(L+1)
        h=harmonic(s[1:])
        out=[0]
        for n in range(1,L+1):out.append(out[-1]+(D//n)**s[0]*h[n-1])
        return out
    T={(0,0):[1]+[0]*L}
    words=Counter({('',0):1})
    for k in range(1,m+1):
        V=Counter()
        for (w,j),c in words.items():
            for delta,v in enumerate(('01','1')):
                for u,r in shuffle(w,v).items():V[u,j+delta]+=c*r
        words=V
        for j in range(k+1):T[k,j]=[0]*(L+1)
        for (w,j),c in words.items():
            s=tuple(len(x)+1 for x in w[:-1].split('1'))
            h=harmonic(s)
            out=T[k,j]
            for n in range(len(s),L+1):out[n]+=c*(h[n]-h[n-1])
    return T

def convolve_nonnegative(a,b):
    if not a or not b:return []
    vmax=max(a)*max(b)*min(len(a),len(b))
    if not vmax:return [0]*(len(a)+len(b)-1)
    w=(vmax.bit_length()+7)//8
    def pack(x):return int.from_bytes(b''.join(e.to_bytes(w,'little') for e in x),'little')
    v=(pack(a)*pack(b)).to_bytes(w*(len(a)+len(b)-1),'little')
    return [int.from_bytes(v[i:i+w],'little') for i in range(0,len(v),w)]

def triangular(A,B,L):
    """sum_{a>b,a+b=S}(a-b) A_a B_b, as exact integers."""
    out=[0]*(L+1)
    def go(lo,hi):
        if hi-lo<2 or 2*lo+1>L:return
        md=(hi+lo)//2
        if lo+md<=L:
            a=A[md:hi];b=B[lo:md]
            X=convolve_nonnegative([i*x for i,x in enumerate(a)],b)
            Y=convolve_nonnegative(a,[(md-lo-i)*x for i,x in enumerate(b)])
            for i in range(min(len(X),L-lo-md+1)):out[lo+md+i]+=X[i]+Y[i]
        go(lo,md);go(md,hi)
    go(0,L+1)
    return out

def exact(m,L,t):
    D=lcm(*range(1,L+1))
    T=tables(m,L,D)
    W=[[0]*(L+1) for _ in range(m+1)]
    for k in range(m+1):
        f=2*(-1)**(m-k)*comb(m,k) # m even: exchange a and b.
        for i in range(k+1):
            for j in range(m-k+1):
                Z=triangular(T[k,i],T[m-k,j],L)
                for S in range(m,L+1,2):W[i+j][S]+=f*Z[S]
    z=F()
    for j in range(m+1):
        p=D**(2*m-j)
        z+=sum((F(W[j][S]*factorial(j+t),p*S**(j+t+1)) for S in range(m,L+1,2)),F())
    return -2**(m-1)*(6 if t else 1)*z

def bound(m,L,t):
    # S>L implies one n exceeds floor(L/m).  Integral bound gives zeta(3/2)<3 and zeta(2)<2.
    N=L//m
    assert N
    return F(m*4**m*9*2**(m-3)*(6 if t else 1)*
             sum(comb(m,j)*factorial(j+t) for j in range(m+1)),2*(t+2)*N**(t+2))

if __name__=='__main__':
    import sys
    from hashlib import sha256
    pinned={(4,12):'cc5866cdc7328d9f9e15d5ae650e1660df9d3e74e20a3e58c6b79db50abd39fe',
            (4,96):'72eab0591f35a854c5e75180fadbaef5f4012ede321a01e8a21967ac77af0bbc',
            (6,12):'a39756aa79a20a390fe350ee49b9ce1da06e2846be126ee23faf48cad7531158',
            (6,96):'ee74ddca469c238fdfcca903771833e5794e7ddfe74458eaa5d4a1ebcfe3973f'}
    for L in map(int,sys.argv[1:] or [12,24,48,96]):
        for m,t in [(4,2),(6,0)]:
            z=exact(m,L,t)
            if (m,L) in pinned:
                assert sha256(str(z).encode()).hexdigest()==pinned[m,L]
            print(m,L,float(z),float(bound(m,L,t)),flush=True)
