#!/usr/bin/env python3
"""Exact weight-10 Euler-word certificate for the logged four-dilogarithm moment.

A result dictionary maps (ordinary endpoint word, level-two endpoint word) to
the rational coefficient of the product of the two tangential hyperlogs at 1.
Input alphabet codes: 0=zero, 1=one, 2=A**(-1), 3=A**(-2).
Output word codes are the letters 0, 1, -1 as usual.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial

@lru_cache(None)
def sh(a,b):
    if not a or not b:return {a+b:1}
    R=Counter()
    for w,k in sh(a[1:],b).items():R[a[:1]+w]+=k
    for w,k in sh(a,b[1:]).items():R[b[:1]+w]+=k
    return dict(R)

A0={((),()):1}
def term(a=(),v=(),c=1):return {(a,v):c}
def comb(*polys):
    R=Counter()
    for P in polys:R.update(P)
    return {w:c for w,c in R.items() if c}
def mul(P,Q):
    R=Counter()
    for (a,v),c in P.items():
        for (b,w),d in Q.items():
            for ab,e in sh(a,b).items():
                for vw,f in sh(v,w).items():R[ab,vw]+=c*d*e*f
    return {w:c for w,c in R.items() if c}
def scale(P,c):return {w:c*d for w,d in P.items() if c*d}
def powr(P,n):
    Q=A0
    for _ in range(n):Q=mul(P,Q)
    return Q
def poly(k,where):
    if where=='A':return term(a=(0,)*(k-1)+(1,),c=-1)
    return term(v=(0,)*(k-1)+(where,),c=-1)

T=term(a=(0,),c=-1)
U=comb(T,term(v=(0,),c=-1))

@lru_cache(None)
def K(n):
    R=scale(powr(T,n+1),F(1,n+1))
    for x in range(n+1):
        R=comb(R,scale(mul(powr(T,n-x),poly(x+1,2)),2*(-1)**x*(factorial(n)//factorial(n-x))))
    return comb(R,scale(poly(n+1,3),-2*(-1)**n*factorial(n)))

@lru_cache(None)
def H(ps):
    p1,p2,p3,p4=ps
    j=4-sum(ps)
    R={}
    for a,b in product(range(p1+1),range(p4+1)):
        P=mul(mul(powr(T,p1-a),powr(U,p4-b)),K(j+2+a+b))
        R=comb(R,scale(P,(-1)**(a+b)))
    for k in (p2+1,p3+1):
        R=mul(R,comb(poly(k,'A'),scale(poly(k,2),-1)))
    return R

def dl(x,y):
    # dlog(a_x-a_y); coincident letters are tangentially split by constants.
    if x==y:return {}
    x,y=sorted((x,y))
    if x==0:return {0:-(y-1)}
    return {0:-(y-1),1:1,**({-1:1} if y-x==2 else {})}

@lru_cache(None)
def differentiate(v):
    R=Counter()
    for i,c in enumerate(v):
        x=v[i-1] if i else 1
        y=v[i+1] if i+1<len(v) else 0
        w=v[:i]+v[i+1:]
        for a,h in dl(x,c).items():R[a,w]+=h
        for a,h in dl(y,c).items():R[a,w]-=h
    return {w:c for w,c in R.items() if c}

def entire_const(w):
    # Nonempty single-letter powers are zero as regularized values at 1.
    return bool(w) and len(set(w))==1

@lru_cache(None)
def transform(v):
    # G(v;1) in the v variable, as ordinary constants times hyperlogs in A.
    if max(v,default=0)<2:
        return {} if entire_const(v) else {(v,()):1}
    R=Counter()
    for (a,w),c in differentiate(v).items():
        for (u,q),d in transform(w).items():R[u,(a,)+q]+=c*d
    return {p:c for p,c in R.items() if c}

def evaluate_input(P):
    R=Counter()
    for (a,v),c in P.items():
        if not v:
            # Regularized endpoint term at v=0.
            R[(),(0,)+a]-=c
            continue
        first,w=v[0],v[1:]
        assert first in (0,2), (first,v)
        alpha=0 if first==0 else 1
        for y,sign in [(first,-1),(1,1)]:
            for (u,q),d in transform((y,)+w).items():
                for aq,g in sh(a,q).items():R[u,(alpha,)+aq]+=c*d*g*sign
    return {p:c for p,c in R.items() if c and not entire_const(p[1])}

def exact_euler_words():
    R=Counter()
    for ps in product((0,1),repeat=4):
        j=4-sum(ps)
        for (a,b),c in evaluate_input(H(ps)).items():
            assert len(a)+len(b)==10
            R[a,b]+=F(768,2**(j+3))*c
    return {p:c for p,c in R.items() if c}


def numerical_words(R,N=70):
    from math import log
    @lru_cache(None)
    def powers(w):
        if not w:return [(1.0,)]+[(0.0,)]*N
        W=powers(w[1:])
        p=len(w)
        out=[];old=[0.0]*(p+1)
        for n in range(N+1):
            if w[0]==0:
                src=list(W[n])+[0.0]*(p+1-len(W[n]))
            else:
                old=[(old[j]-(W[n-1][j] if j<len(W[n-1]) else 0.0))/w[0] for j in range(p+1)] if n else old
                src=old
            q=[0.0]*(p+1)
            if n:
                for j in range(p,-1,-1):q[j]=(src[j]-(j+1)*(q[j+1] if j<p else 0.0))/n
            else:
                for j in range(p):q[j+1]=src[j]/(j+1)
            out.append(tuple(q))
        return out
    @lru_cache(None)
    def half(w):
        return sum(0.5**n*sum(c*log(0.5)**j for j,c in enumerate(P)) for n,P in enumerate(powers(w)))
    @lru_cache(None)
    def atone(w):
        return sum((-1)**i*half(tuple(1-a for a in w[:i][::-1]))*half(w[i:]) for i in range(len(w)+1))
    assert abs(atone((0,1))+1.6449340668482264)<1e-14
    assert abs(atone((1,0))-1.6449340668482264)<1e-14
    assert abs(atone((-1,))-log(2))<1e-14
    return sum(float(c)*atone(a)*atone(b) for (a,b),c in R.items())


def first_ramification_cut(R):
    """Coefficient of motivic log(2) in the one-letter coaction cut.

    Flatten endpoint products by shuffle, and leave the remaining word formal.
    In G ordering the left neighboring endpoint is 1 and right endpoint is 0.
    Unit tangents send all zero-distance log constants to zero.
    """
    W=Counter()
    for (a,b),c in R.items():
        for w,d in sh(a,b).items():W[w]+=c*d
    out=Counter()
    for w,c in W.items():
        if not c:continue
        for i,x in enumerate(w):
            l=w[i-1] if i else 1
            r=w[i+1] if i+1<len(w) else 0
            d=(abs(l-x)==2)-(abs(r-x)==2)
            if d:out[w[:i]+w[i+1:]]+=c*d
    return {w:c for w,c in out.items() if c}

if __name__=='__main__':
    import hashlib,json,sys
    assert transform((2,))=={((),(1,)):1}
    assert transform((3,))=={((),(1,)):1,((),(-1,)):1}
    assert transform((0,3))=={((),(0,1)):2,((),(0,-1)):2}
    assert transform((3,3))=={((),(1,1)):1,((),(-1,1)):1,((),(1,-1)):1,((),(-1,-1)):1}
    R=exact_euler_words()
    data=json.dumps([[a,b,str(c)] for (a,b),c in sorted(R.items())],separators=(',',':'))
    if '--json' in sys.argv:
        print(data)
        raise SystemExit
    digest=hashlib.sha256(data.encode()).hexdigest()
    assert len(R)==751 and digest=='b2d7497971b8ca2e0ac96218d4abbd031e90c0a9e608cf561cb7c9e22aa03e0a'
    print(len(R),digest)
    assert first_ramification_cut(R)=={}
    print('First log(2) coaction cut cancels word by word.')
    v=numerical_words(R)
    assert abs(v-185.1427106500198)<2e-8
    print('Separate midpoint path-composition numerical control:', v)
    print('Rational coefficients are exact; endpoint words use tangential regularization.')
