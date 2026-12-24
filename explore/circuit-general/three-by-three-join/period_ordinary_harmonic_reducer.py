#!/usr/bin/env python3
"""Closed rational reduction of fixed-letter simple-pole log masters.

Terminal labels (False,n,d,k) denote A of F^n I2^((d-k)/2) h_k.
Labels (True,n,0,0) denote the bare odd-F mixed integral.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb

def add(*rows):
    c=Counter()
    for scalar,row in rows:
        for k,v in row.items():c[k]+=scalar*v
    return {k:v for k,v in c.items() if v}

def mul(A,B):
    Q=Counter()
    for (p,q),c in A.items():
        for (u,v),e in B.items():Q[p+u,q+v]+=c*e
    return {k:v for k,v in Q.items() if v}

@lru_cache(None)
def ph(d,k):
    assert d>=k>=0 and (d-k)%2==0
    Q=Counter()
    for j in range(k//2+1):
        a=F(comb(k,2*j)) * F(-3,4)**j
        for z in range(k-2*j+1):
            Q[2*j+z,k-2*j-z]+=a*comb(k-2*j,z)*F(-1,2)**z
    R=dict(Q)
    for _ in range((d-k)//2):R=mul(R,{(2,0):1,(1,1):-1,(0,2):1})
    return R


def diff(P,j):
    return {(p-(j==0),q-(j==1)):c*(q if j else p)
            for (p,q),c in P.items() if (q if j else p)}

def reduce_poly(n,P,mix=False):
    return add(*[(v,reduce(n,p,q,mix)) for (p,q),v in P.items()])

@lru_cache(None)
def _harmonic(n,d,k):
    assert n%2==0
    rep=(k==0 or k%6==4) if d%2==0 else (k%6==1)
    if rep:return {(False,n,d,k):F(1)}
    j=k-1
    a,b={1:(2,1),2:(1,2)}[j%3]
    return add((-F(b,a),_harmonic(n,d,k-2)),
               (-F(2,a*(n+1)),reduce_poly(n+1,diff(ph(d-1,j),1),True)))

@lru_cache(None)
def _decompose(p,q):
    # Project inversion u->-u, then use u=(w-wbar)/(i sqrt(3)), v=(w+wbar)/2.
    d=p+q; C=Counter()
    for i in range(q+1):
        U=p+i; V=q-i
        if U%2:continue
        c=F(comb(q,i),2**i)*F(-1,3)**(U//2)*F(1,2**V)
        for j in range(U+1):
            for l in range(V+1):
                a=U-j+V-l
                C[a,d-a]+=c*(-1)**j*comb(U,j)*comb(V,l)
    assert all(C[a,b]==C[b,a] for a,b in C)
    D={a-b:v*(1 if a==b else 2) for (a,b),v in C.items() if a>=b and v}
    assert add(*[(v,ph(d,k)) for k,v in D.items()])==add((F(1,2),{(p,q):1}),
        *[(F(1,2)*(-1)**(p+j)*comb(q,j),{(p+j,q-j):1}) for j in range(q+1)])
    return D

@lru_cache(None)
def reduce(n,p,q,mix=False):
    assert n>=1 and min(p,q)>=0
    if n%2:
        if not mix:return {}
        if not p+q:return {(True,n,0,0):F(1)}
        if p==0:return reduce(n,q,0,True)
        rows=[]
        if p>=2:rows.append((F(p-1,n+1),reduce(n+1,p-2,q,False)))
        if q:rows.append((F(q,n+1),reduce(n+1,p-1,q-1,True)))
        return add(*rows)
    if mix:
        return add((F(1,2),reduce(n,p,q,False)),(F(1,2),reduce(n,q,p,False)),
            *[(-F(1,2)*(-1)**(p+i)*comb(q,i),reduce(n,q-i,p+i,False)) for i in range(q+1)])
    return add(*[(v,_harmonic(n,p+q,k)) for k,v in _decompose(p,q).items()])
