#!/usr/bin/env python3
"""Definite unheated finite reference integral upper bounds from sparse old geometry."""
from math import prod, factorial, comb, isqrt
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from sympy import Matrix
import json
D=json.loads("{\"edges\":[[0,4],[0,6],[0,8],[1,2],[1,5],[1,7],[1,9],[2,3],[2,6],[3,5],[4,7],[4,9],[5,6],[5,8],[6,7],[8,9],[3,4]],\"C\":[[0,0,0,-1,1,0,0,-1,0,-1,0,0,0,0,0,0,0],[1,-1,0,1,0,-1,0,0,1,0,1,0,0,0,0,0,0],[1,-1,0,1,0,0,-1,0,1,0,0,1,0,0,0,0,0],[0,0,0,-1,1,0,0,0,-1,0,0,0,1,0,0,0,0],[0,1,-1,-1,1,0,0,0,-1,0,0,0,0,1,0,0,0],[0,0,0,1,0,-1,0,0,1,0,0,0,0,0,1,0,0],[0,-1,1,1,0,0,-1,0,1,0,0,0,0,0,0,1,0],[-1,1,0,0,0,0,0,1,-1,0,0,0,0,0,0,0,1]],\"I\":[2,3,6,7,10,12,14,15]}")
C=Matrix(D["C"]); edges=D["edges"]; old=16
active=[edges.index(x) for x in [[0,8],[1,2],[2,3],[5,6]]]; e=edges.index([0,4])
axes=active+[e]; held=[j for j in range(17) if j not in axes]
A0=sum(((1000 if j in D["I"] or j==16 else 1)*(C[:,j]*C[:,j].T) for j in held),Matrix.zeros(8))
# Multi-affine coefficient extraction by full binary Möbius subtraction.
def mob(vals,n):
    v=list(vals)
    for j in range(n):
        for i in range(1<<n):
            if i&(1<<j):v[i]-=v[i^(1<<j)]
    return v
vals=[]; contractions=[]
for S in range(32):
    A=A0+sum((C[:,j]*C[:,j].T for q,j in enumerate(axes) if S&(1<<q)),Matrix.zeros(8))
    det=A.det(); assert det>0;vals.append(det)
    G=C[:,:old].T * A.inv() * C[:,:old] * det
    assert all(x.q==1 for x in G)
    contractions.append([[int(G[i,j]) for j in range(old)] for i in range(old)])
D32=list(map(int,mob(vals,5))); assert min(D32)>0
a,d=D32[:16],D32[16:]
D0=[[mob([x[i][j] for x in contractions],5)[:16] for j in range(old)] for i in range(old)]
D1=[[mob([x[i][j] for x in contractions],5)[16:] for j in range(old)] for i in range(old)]
L=[45,39,39,29]
def bound(num,den,*occ):
    v=list(map(F,num))
    for i,j in enumerate(active):
        if j not in occ:continue
        assert all(v[S]==0 for S in range(16) if S&(1<<i)),(j,occ)
        for S in range(16):
            if S&(1<<i):v[S]=v[S^(1<<i)]/L[i]
    return max(abs(x/y) for x,y in zip(v,den))
Jmax=bound(d,a); invJ=bound(a,d)
K=[[max(bound(D0[i][j],a,i,j),bound(D1[i][j],d,i,j)) for j in range(old)] for i in range(old)]
h=[bound(D0[i][e],a,i) for i in range(old)]
for j in range(old):K[j][e]=K[e][j]=h[j]
cutgroup={0,1,2,3,8,9}
cut=[int(u in cutgroup)-int(v in cutgroup) for u,v in edges[:old]]
curr0=[bound([cut[i]*v+w for v,w in zip(a,D0[i][e])],a,i) for i in range(old)]
def current(i,Lambda):
    if i==e:return Lambda+Jmax
    return max(curr0[i],abs(cut[i]),bound([cut[i]*v-Lambda*w for v,w in zip(d,D0[i][e])],d,i))
def det8(cols):
    A=[[int(C[i,j]) for j in cols] for i in range(8)]
    prev=1;sign=1
    for j in range(7):
        p=next((p for p in range(j,8) if A[p][j]),None)
        if p is None:return 0
        if p!=j:A[p],A[j]=A[j],A[p];sign=-sign
        z=A[j][j]
        for u in range(j+1,8):
            for v in range(j+1,8):A[u][v],w=divmod(A[u][v]*z-A[u][j]*A[j][v],prev);assert w==0
        prev=z
    return sign*A[-1][-1]
minors={sum(1<<j for j in s):abs(det8(s)) for s in combinations(range(old),8)}
I=list((s,65535-s,a*minors[65535-s]) for s,a in minors.items() if a and minors[65535-s])
assert len(I)==1240 and all(w==1 for _,_,w in I)
@lru_cache(None)
def ind(S):return tuple(j for j in range(old) if S&(1<<j))
# Dyadic coefficientwise majorants, each array polynomial in compact s.
unit=1<<96
def ru(x):return -(-x*unit).__floor__()
def up(x):return (x+unit-1)//unit
hJ=[bound(D0[i][e],d,i) for i in range(old)]
K0=[[bound(D0[i][j],a,i,j) for j in range(old)] for i in range(old)]
K1=[[min(h[i]*hJ[j],h[j]*hJ[i]) for j in range(old)] for i in range(old)]
for j in range(old):
  K0[j][e]=K0[e][j]=h[j];K1[j][e]=K1[e][j]=F(0)
Kints=[[(ru(K0[i][j]),ru(K1[i][j])) for j in range(old)] for i in range(old)]
@lru_cache(None)
def H(S):
    if not S:return (unit,)
    i,*J=ind(S); T=S^(1<<i)
    f=[0]*(min(S.bit_count()//2,6)+1)
    for j in J:
        a0,a1=Kints[i][j]
        for k,x in enumerate(H(T^(1<<j))):
            f[k]+=a0*x
            if k+1<len(f):f[k+1]+=a1*x
    return tuple(map(up,f))
@lru_cache(None)
def Hmix(S):return ru(prod(h[i] for i in ind(S) if i!=e))
cur=[[(0,0,ru(curr0[i])),(1,0,ru(h[i])),(1,1,ru(hJ[i]))] if i!=e else [(0,0,ru(Jmax)),(0,1,unit)] for i in range(old)]
def cpoly(S):
    f={(0,0):unit}
    for i in ind(S):
        n={}
        for (p,k),x in f.items():
            for a,b,y in cur[i]:
                if p+a<=6 and k+b<=7:
                    q=(p+a,k+b);n[q]=n.get(q,0)+x*y
        f={q:up(x) for q,x in n.items()}
    return f
A=min(a[S]*prod(L[i] for i in range(4) if S&(1<<i)) for S in range(16))
Aroot=isqrt(A); assert Aroot>0
old_int=F(prod(L)*16,81*A*Aroot)
ret=[[ [0 for n in range(7)] for k in range(8)] for l in range(5)]
for S,comp,w in I:
    f=cpoly(comp); q={}
    for l in range(5):
        for T in combinations(ind(S),2*l):
            mask=sum(1<<i for i in T);eT=int(e in T)
            assert l>=eT
            for n,x in enumerate(H(S^mask)):
                if n+l-eT>6:continue
                key=(l,eT,n+l-eT);q[key]=q.get(key,0)+up(x*Hmix(mask))
    for (l,eT,n0),x in q.items():
        v=ru(F(x,unit)*invJ**(l-eT+1))
        for (p,k),y in f.items():
            n=n0+p
            if n<=6:
                assert n>=l+k-1 or v*y==0,(l,k,n)
                ret[l][k][n]+=up(v*y)
def prod_up(l,n,t0):
    return prod(1+i*t0 for i in range(l))*prod(1+F(2*j+3,2)*t0 for j in range(n+1,7))
t0=F(1,512)
U=[F(0) for j in range(8)]
V=[F(0) for j in range(8)]
for l in range(5):
    for k in range(8):
        for n in range(7):
            if not ret[l][k][n]:continue
            B=F(ret[l][k][n],unit)*old_int*10**28*2**l*factorial(n)
            E=1+n-l-k
            assert E>=0
            if E==0:
                area=sum(range(l))+sum(F(2*j+3,2) for j in range(n+1,7))
            else:area=t0**(E-1)
            U[k]+=B*prod_up(l,n,t0)*area
            shifts=[F(i) for i in range(l)]+[F(2*j+3,2) for j in range(n+1,7)]
            second=(sum(x*y for x,y in combinations(shifts,2)) if E==0
                    else sum(shifts) if E==1 else t0**(E-2))
            V[k]+=B*prod_up(l,n,t0)*second
def ceil(x):return -(-x).__floor__()
print(json.dumps(dict(rate_upper=list(map(str,map(ceil,U))),quadratic_remainder_upper=list(map(str,map(ceil,V))),cutoff_t0=str(t0),
                     old_int_upper=str(old_int),term_capped_minors=len(I))))
