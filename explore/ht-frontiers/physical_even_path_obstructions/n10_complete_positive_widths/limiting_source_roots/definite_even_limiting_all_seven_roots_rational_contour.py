#!/usr/bin/env python3
"""Prove nonreal limiting roots with exact rational contour/Rouche homotopy."""
import sys,json,hashlib
from fractions import Fraction as F
from math import comb,isqrt
D=json.load(open(sys.argv[1]))
I=[tuple(map(F,x)) for x in D.get("coefficients",D.get("interval_coefficients"))]
C=[(a+b)/2 for a,b in I]; E=[(b-a)/2 for a,b in I]; n=len(C)-1
assert n==7 and I[-1][1]<0 and all(w>=0 for w in E)
def norm(a):return a[0]*a[0]+a[1]*a[1]
def absup(a):
    B=1<<32; z=norm(a)*B**2
    return F(1+isqrt(z.numerator//z.denominator),B)
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def times(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def scale(s,a):return s*a[0],s*a[1]
def sub(a,b):return plus(a,scale(-1,b))
def poly(a):
    out=(F(0),F(0))
    for c in C[::-1]:out=plus(times(out,a),(c,F(0)))
    return out
def one(a,b):
    m=scale(F(1,2),plus(a,b)); h=absup(scale(F(1,2),sub(b,a)))
    z=[(F(1),F(0))]
    for k in range(n):z.append(times(z[-1],m))
    coeff=[]
    for j in range(n+1):
        T=(F(0),F(0))
        for k in range(j,n+1):T=plus(T,scale(comb(k,j)*C[k],z[k-j]))
        coeff.append(T)
    lim=absup(m)+h
    B=sum(absup(coeff[j])*h**j for j in range(1,n+1))+sum(E[j]*lim**j for j in range(n+1))
    return norm(coeff[0])>B**2
def cover(a,b,depth):
    if one(a,b):return [a]
    if depth<=0:return None
    m=scale(F(1,2),plus(a,b))
    A=cover(a,m,depth-1)
    if A is None:return None
    B=cover(m,b,depth-1)
    return None if B is None else A+B
def rectangle(rect):
    l,r,b,t=rect
    corners=[(l,b),(r,b),(r,t),(l,t)]
    V=[]
    for j in range(4):
        L=cover(corners[j],corners[(j+1)%4],8)
        if L is None:return None
        V+=L
    P=[poly(a) for a in V]; count=0
    assert all(z[1] for z in P)
    for a,b in zip(P,P[1:]+P[:1]):
        if a[1]*b[1]<0:
            x=(a[0]*b[1]-b[0]*a[1])/(b[1]-a[1])
            if x>0: count+=1 if b[1]>0 else -1
    return count,len(V)
rects=[tuple(map(F,row)) for row in [('0.19','0.27','0.39','0.47'),('-.284','-.204','.12','.2')]]
complex_receipt=[]
for row in rects:
    w=rectangle(row)
    assert w and w[0]==1
    complex_receipt.append(dict(box=list(map(str,row)),winding=w[0],segments=w[1]))
def iv(x):
    lo=hi=F(0)
    for j,(a,b) in enumerate(I):
        ca,cb=sorted((x**j*a,x**j*b))
        lo+=ca;hi+=cb
    return lo,hi
def sign(v):return 1 if v[0]>0 else -1 if v[1]<0 else 0
real_receipt=[]
for l,r,s in [('-.028','-.015',1),('.003','.0055',-1),('3.62','3.87',1)]:
    l,r=F(l),F(r)
    assert sign(iv(l))==s and sign(iv(r))==-s
    real_receipt.append(dict(interval=list(map(str,(l,r))),endpoint_signs=[s,-s]))
# Clear disjointness is evident from given coordinate bounds; exact checks:
assert rects[0][0]>rects[1][1] and min(z[2] for z in rects)>0
assert all(F(a['interval'][1])<F(b['interval'][0]) for a,b in zip(real_receipt,real_receipt[1:]))
assert 2*len(complex_receipt)+len(real_receipt)==n
assert I[-1][1] < -F(14,5) and max(max(map(abs,q)) for q in I[:-1])<11
assert 1+F(11,F(14,5))<5
print(json.dumps(dict(real=real_receipt, nonreal_upper=complex_receipt,
                      nonreal_lower='complex conjugate rectangles',all_simple=True,
                      eventually_uniform_cauchy_bound='5',
                      sourceReceiptSHA256=hashlib.sha256(open(sys.argv[1], 'rb').read()).hexdigest(),
                      rootVariable='raw z = xi/r + 1/g'),indent=2))
