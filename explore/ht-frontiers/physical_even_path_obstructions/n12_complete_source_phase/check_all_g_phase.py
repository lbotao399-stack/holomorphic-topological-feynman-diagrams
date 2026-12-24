#!/usr/bin/env python3
"""Independent exact all-g validation from 8 directed pure-source coefficient intervals."""
import json,sys
from fractions import Fraction as F
from itertools import product
from math import comb
L=[tuple(map(F,z)) for z in json.load(open(sys.argv[1]))["coefficients"]]
assert len(L)==8 and all(lo<hi for lo,hi in L)
D=(F(0),F(0))
def scale(c,s):
 return tuple(sorted(x*s for x in c))
def add(c,d):
 return tuple(c[j]+d[j] for j in range(2))
def plus(a):
 x=D
 for g in a:x=add(x,g)
 return x
def weights(n,j,l,u):
 return [sum(F(comb(k,h)*comb(j,h),comb(n,h))*l**(k-h)*(u-l)**h for h in range(min(k,j)+1)) for k in range(n+1)]
def bern(a,l,u):
 n=len(a)-1
 h=[plus(scale(x,s) for x,s in zip(a,weights(n,j,l,u))) for j in range(n+1)]
 return min(x[0] for x in h),max(x[1] for x in h)
def univs(name,a,l,u,sign,depth=9):
 done=[]
 def rec(l,u,n):
  b=bern(a,l,u)
  margin=b[0] if sign==1 else -b[1]
  if margin>0:
   done.append(margin);return
  assert n,(name,str(l),str(u),[float(x) for x in b])
  m=(l+u)/2;rec(l,m,n-1);rec(m,u,n-1)
 rec(l,u,depth)
 print(name,'cells',len(done),'witness sign',sign,'least Bernstein margin',float(min(done)))
def signat(a,y):
 return plus(scale(c,y**j) for j,c in enumerate(a))
N=[F(1)]+[F(0)]*7
for _ in range(4):
 N=[sum(F(comb(j,k))*N[k]/(j-k+1) for k in range(j+1)) for j in range(8)]
M=[v/2**k for k,v in enumerate(N)]
assert M[:3]==[F(1),F(1),F(13,12)]
delta=F(1,250)
edge=F(36,5)
pureLower=F(21,2);pureUpper=F(56,5)
dP=[scale(L[j],j) for j in range(1,8)]
univs("P' on low-source range",dP,F(0),3*delta,1)
assert L[0][1]<0<signat(L,delta)[0]
univs("P strictly positive on central raw interval",L,delta,pureLower,1)
assert signat(L,pureUpper)[1]<0
univs("d/ds [s^7 P(1/s)] increasing high-source reciprocal", [scale(L[7-j],j) for j in range(1,8)],F(0),1/pureLower,1)
a=[[D]*8 for k in range(8)]
for k in range(8):
 for j in range(k,8):a[k][j-k]=scale(L[j],F(comb(j,k))*M[j-k])
B=a[0]
univs("B' strictly positive in low-y window",[scale(B[j],j) for j in range(1,8)],F(0),delta,1)
lowL,lowU=F(196,100000),F(198,100000)
assert signat(B,lowL)[1]<0<signat(B,lowU)[0]
# Direct tensor-Bernstein positivity on 0<=w<=delta, delta<=y<=edge.
mins=[]
def bv(l,h,n):
 ws=[weights(7,j,F(0),delta) for j in range(8)]
 ys=[weights(7,j,l,h) for j in range(8)]
 T=[[plus(scale(s,ws[k][j]*ys[u][v]) for j,row in enumerate(a) for v,s in enumerate(row)) for u in range(8)] for k in range(8)]
 v=min(t[0] for row in T for t in row)
 if v>0:
  mins.append(v);return
 assert n,('central bivariate assertion',str(l),str(h),float(v))
 t=(l+h)/2;bv(l,t,n-1);bv(t,h,n-1)
bv(delta,edge,10)
print("A(w,y) strictly positive in low-w central strip",len(mins),float(min(mins)))
assert signat(B,edge)[0]>0
# A_k/y^(7-k) as polynomials in reciprocal s=1/y.
for k in range(1,8):
 c=a[k][:8-k][::-1]
 univs(f"A coefficient k={k} strictly negative for y>=36/5",c,F(0),1/edge,-1)
univs("reciprocal normalized boundary slope positive", [scale(B[7-j],j) for j in range(1,8)],F(0),1/edge,1)
hiL,hiU=F(77,10),F(41,5)
assert signat(B,hiL)[0]>0>signat(B,hiU)[1]
# Exact strict log concavity in both independent unit intervals of the unscaled B4.
# On (0,1) proportional density u^3. On (1,2) put t=u-1, use the box polynomial.
import sympy as S
t=S.Symbol("t")
H=1+3*t+3*t*t-3*t**3
K=S.Poly(S.diff(H,t)**2-H*S.diff(H,t,2),t)
univs("(B4')^2-B4*B4'' on (1,2), up to scale",[(F(int(K.nth(j))),F(int(K.nth(j)))) for j in range(K.degree()+1)],F(0),F(1),1)
print("BOUNDARY_BRACKETS",str(lowL),str(lowU),str(hiL),str(hiU))
print("ALL-G: 2,1,0 positive simple roots at the two ordered boundary entries, with no physical positive-root collision.")
# For fixed 0<=w<=delta, differentiate s^7 A(w,1/s) in s.
G=[[D for _ in range(8)] for _ in range(8)]
for k in range(8):
 for j in range(k,8):
  n=7-j+k
  if n:
   G[k][n-1]=scale(L[j],F(comb(j,k))*M[j-k]*n)
weights_w=[weights(7,k,F(0),delta) for k in range(8)]
weights_s=[weights(7,k,F(0),1/edge) for k in range(8)]
bounds=[plus(scale(c,weights_w[i][k]*weights_s[j][u]) for k,row in enumerate(G) for u,c in enumerate(row)) for i in range(8) for j in range(8)]
assert min(c[0] for c in bounds)>0
print('small-w high-y normalized source derivative in reciprocal y is strictly positive:',float(min(c[0] for c in bounds)))
