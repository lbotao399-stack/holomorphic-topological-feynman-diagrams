#!/usr/bin/env python3
# Exact independent source-ledger check at r=2 from complete 12x12 Gaussian.
from itertools import combinations
from functools import lru_cache
from sympy import Matrix,zeros,diag,Rational as Q
import json
CINPUT="{\"edges\":[[0,4],[0,6],[0,8],[1,2],[1,5],[1,7],[1,9],[2,3],[2,6],[3,5],[4,7],[4,9],[5,6],[5,8],[6,7],[8,9],[3,4]],\"C\":[[0,0,0,-1,1,0,0,-1,0,-1,0,0,0,0,0,0,0],[1,-1,0,1,0,-1,0,0,1,0,1,0,0,0,0,0,0],[1,-1,0,1,0,0,-1,0,1,0,0,1,0,0,0,0,0],[0,0,0,-1,1,0,0,0,-1,0,0,0,1,0,0,0,0],[0,1,-1,-1,1,0,0,0,-1,0,0,0,0,1,0,0,0],[0,0,0,1,0,-1,0,0,1,0,0,0,0,0,1,0,0],[0,-1,1,1,0,0,-1,0,1,0,0,0,0,0,0,1,0],[-1,1,0,0,0,0,0,1,-1,0,0,0,0,0,0,0,1]],\"I\":[2,3,6,7,10,12,14,15]}"
P=1000033
x=json.loads(CINPUT)
Old=Matrix(x['C']); edges0=x['edges']; E=edges0.index([0,4]); marked0=set(x['I'])
old=list(range(16)); m=4; new=[18+2*k for k in range(m)]
edges=edges0+sum(([[0,10+k],[4,10+k]] for k in range(m)),[])
C=zeros(8+m,len(edges)); C[:8,:17]=Old
for k in range(m): C[8+k,E],C[8+k,17+2*k],C[8+k,18+2*k]=-1,1,-1
V={0,1,2,3,8,9}; B=zeros(len(edges),10+m)
for i,(a,b) in enumerate(edges): B[i,a],B[i,b]=1,-1
assert B.T*C.T==zeros(10+m,8+m)
xi=Q(997); g0=Q(1); Xi=Q(2001,2); v=Q(2); delta=xi-Xi
b=1/(Xi+v/g0)
tref=[1/xi if j==E else Q(1000) if j in marked0 or j==16 else Q(1) for j in range(17)]+[g0]*(2*m)
src=diag(*[1/t for t in tref])*B*Matrix([Q(j in V) for j in range(10+m)])
def red(x):
 a,z=Q(x).as_numer_denom()
 return (int(a)*pow(int(z),-1,P))%P
@lru_cache(None)
def minor(js): return red(Old[:,list(js)].det(method='domain-ge'))
minors=[]
for js in combinations(old,8):
 ms=tuple(k for k in old if k not in js)
 d=minor(js)*minor(ms)%P
 if d: minors.append((js,ms,(-1)**sum(j<i for j in js for i in ms)*d%P))
assert len(minors)==1240
def coeff(cur,rawCov):
 Y=list(map(red,cur)); K={k:red(z) for k,z in rawCov.items()}
 @lru_cache(None)
 def haf(ids):
  if not ids:return 1
  i,*T=ids
  return sum(K[i,t]*haf(tuple(T[:j]+T[j+1:])) for j,t in enumerate(T))%P
 o=0
 for js,ms,d in minors:
  for j in js:d=d*Y[j]%P
  o=(o+d*haf(ms+tuple(new)))%P
 return o
def trial(point,gm,qs):
 xs,ys,zs,ws=point
 assert sum(qs)==v and all(0<q<1 for q in qs) and gm>0
 oldTs=tref[:17]
 for j,s in zip((2,3,7,12),point):oldTs[j]=1000*s
 us=[Q(1,8),Q(1,4),Q(1,4),Q(3,8)]; vv=v/gm
 rs=[1/(vv*u) for u in us]
 c=1/(Xi+vv*(gm/g0-1)); assert b==c/(1+c*vv)
 raw=oldTs[:] ; raw[E]=c
 for q,r in zip(qs,rs):raw+=[q*r,(1-q)*r]
 assert all(t>0 for t in raw)
 A0=Old*diag(*[t if i!=E else 0 for i,t in enumerate(oldTs)])*Old.T
 edge=Old[:,E]; A=A0+b*edge*edge.T
 grav=A.inv(); J=(edge.T*grav*edge)[0]; Qret=1-b*J
 M=C*diag(*raw)*C.T; Mi=M.inv()
 y=src-C.T*Mi*C*diag(*raw)*src; K=C.T*Mi*C
 Aold=Old.T*grav*Old; h=Old.T*grav*edge
 y0=[src[i]-delta*b*h[i] if i!=E else 1/b+delta*Qret for i in range(17)]
 for i in range(17): assert y[i]==y0[i]*(b/c if i==E else 1)
 for j in new:assert y[j-1]+y[j]==1/g0
 prodR=Q(1)
 for r in rs:prodR*=r
 assert M.det()==prodR*(1+c*vv)*A.det()
 factors={j:1/r for j,r in zip(new,rs)}
 K0={}
 for i,j in combinations(old+new,2):
  K0[i,j]=(Aold[i,j] if j<17 else Qret if i==E else -b*h[i] if i<17 else -b*Qret)
  assert K[i,j]==K0[i,j]*factors.get(i,1)*factors.get(j,1)*(b/c if E in (i,j) else 1), (i,j)
 Araw=coeff(y,{k:K[k] for k in K0})
 Anorm=coeff(y0,K0)
 gauge=red(b/(c*prodR))
 assert Araw and Anorm and Araw==Anorm*gauge%P
 return dict(old=list(map(str,point)),gm=str(gm),full=Araw,reduced=Anorm,gauge=gauge)
receipts=[trial((1,1,1,1),Q(2),[Q(1,5),Q(2,5),Q(3,5),Q(4,5)]),trial((2,3,4,Q(1,2)),Q(4),[Q(1,7),Q(2,7),Q(5,7),Q(6,7)])]
print(json.dumps(dict(p=P,m=m,xi=str(xi),signed_minors=len(minors),receipts=receipts)))
