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
 T=(F(1,21),)*2; X=(0,0)
 ys=list(map(F,['0','1','2','3','3.6','4.2','4.3','4.42','4.55']))
 hs=[(1095,1189),(1085,1189),(1073,1178),(1061,1169),(1047,1162),(1045,1154),(1040,1152),(1035,1150)]
 hs=[(F(v,256),F(w,256)) for v,w in hs]
 assert all(max(A[0],H[0])<min(A[1],H[1]) for A,H in zip(hs,hs[1:]))
 assert ctr(D,T,(F('3.625'),)*2,X,B)[0]>0>ctr(D,T,(ys[-1],)*2,X,B)[1]
 assert hs[-1][1]<ys[-1]
 for j,(l,u,H) in enumerate(zip(ys,ys[1:],hs)):
  if len(sys.argv)>2 and j!=int(sys.argv[2]):continue
  Y=l,u
  assert ctr(P,T,(H[0],)*2,Y,B)[0]>0>ctr(P,T,(H[1],)*2,Y,B)[1]
  def c(Q):return ctr(Q,T,H,Y,B)
  N=c(Ph); assert N[1]<0
  I=neg(inv(neg(N))); K=times(c(L),I)
  J=times(plus(plus(c(M),times(normal(c(deriv(L,1)),-2),K)),times(c(deriv(Ph,1)),poweri(K,2))),I)
  V=neg(plus(plus((F(1),F(1)),normal(times(times(T,Y),K),3)),normal(times(times(poweri(T,2),poweri(Y,3)),J),2)))
  assert V[0]<=V[1]<0
  print(j,l,u,tuple(map(str,H)),tuple(map(float,V)),flush=True)
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()})
