#!/usr/bin/env python3
from finite_gauge_portable import *
def main(C,B):
 eps=F(1,10**9)
 for k in range(8):C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate((C[k]+[Z]*(8-k))[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 P=make(C); Ph=deriv(P,1); L={}
 for (i,j,k),v in P.items():
  if k:
   assert i and k%2==0
   L[i-1,j,k-2]=v*F(k,2)
 M={(i-1,j,k-2):v*F(k,2) for (i,j,k),v in L.items() if k}

 D={}
 for (i,j,k),v in P.items():D[i,j+k,0]=D.get((i,j+k,0),Z)+v

 D={}
 for (i,j,k),v in P.items():D[i,j+k,0]=D.get((i,j+k,0),Z)+v
 T=F(1,24),F(1,23); X=(0,0)
 YS=list(map(F,['0','1','2','3','3.6','4.2','4.5']))
 HS=[(F(v,256),F(w,256)) for v,w in [(1082,1159),(1071,1159),(1060,1148),(1049,1137),(1038,1126),(1027,1115)]]
 oldY=list(map(F,['0','1','2','3','3.6','4.4']))
 oldH=[(F(v,2048),F(w,2048)) for v,w in [(8491,9195),(8447,9173),(8359,9118),(8282,9019),(8172,8953)]]
 assert all(max(U[0],V[0])<min(U[1],V[1]) for U,V in zip(HS,HS[1:]))
 assert all(max(U[0],V[0])<min(U[1],V[1])
            for a,b,U in zip(YS,YS[1:],HS)
            for c,d,V in zip(oldY,oldY[1:],oldH) if max(a,c)<=min(b,d))
 assert ctr(D,T,(F('3.625'),)*2,X,B)[0]>0>ctr(D,T,(YS[-1],)*2,X,B)[1]
 assert HS[-1][1]<YS[-1]
 for j,(l,u,H) in enumerate(zip(YS,YS[1:],HS)):
  if len(sys.argv)>2 and j!=int(sys.argv[2]):continue
  Y=l,u
  assert ctr(P,T,(H[0],)*2,Y,B)[0]>0>ctr(P,T,(H[1],)*2,Y,B)[1]
  def c(Q):return ctr(Q,T,H,Y,B)
  N=c(Ph); assert N[1]<0
  I=neg(inv(neg(N))); K=times(c(L),I)
  J=times(plus(plus(c(M),times(normal(c(deriv(L,1)),-2),K)),times(c(deriv(Ph,1)),poweri(K,2))),I)
  V=neg(plus(plus((F(1),F(1)),normal(times(times(T,Y),K),3)),normal(times(times(poweri(T,2),poweri(Y,3)),J),2)))
  assert F(-4)<V[0]<=V[1]<F(-8,25)
  print(j,l,u,tuple(map(str,H)),tuple(map(float,V)),flush=True)
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()})
