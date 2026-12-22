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
 yc=list(map(F,['0','1','2','3','3.6','4.25']))
 a=[('126467/32768','694501/163840'),('315173/81920','138713/32768'),
    ('62707/16384','690679/163840'),('312209/81920','685843/163840'),('77633/20480','682021/163840')]
 d=[('163651/40960','709789/163840'),('325781/81920','708619/163840'),
    ('646453/163840','705109/163840'),('642397/163840','699181/163840'),('159283/40960','694501/163840')]
 D={}
 for (i,j,k),v in P.items():D[i,j+k,0]=D.get((i,j+k,0),Z)+v
 AT=[tuple(map(F,H)) for H in a];DT=[tuple(map(F,H)) for H in d]
 assert all(max(S[0],R[0])<min(S[1],R[1]) for S,R in zip(AT,DT))
 for T,A in [((F(1,64),F(1,40)),AT),((F(1,40),F(1,32)),DT)]:
  X=(0,0)
  assert all(max(U[0],V[0])<min(U[1],V[1]) for U,V in zip(A,A[1:]))
  assert ctr(D,T,(F('3.625'),)*2,X,B)[0]>0>ctr(D,T,(yc[-1],)*2,X,B)[1]
  assert A[-1][1]<yc[-1]
  for l,u,H in zip(yc,yc[1:],A):
   Y=l,u
   def c(Q):return ctr(Q,T,H,Y,B)
   xl=ctr(P,T,(H[0],)*2,Y,B)[0];xu=ctr(P,T,(H[1],)*2,Y,B)[1]

   assert xl>0>xu
   N=c(Ph)
   assert N[1]<0
   I=neg(inv(neg(N))); K=times(c(L),I)
   J=times(plus(plus(c(M),times(normal(c(deriv(L,1)),-2),K)),times(c(deriv(Ph,1)),poweri(K,2))),I)
   V=neg(plus(plus((F(1),F(1)),normal(times(times(T,Y),K),3)),normal(times(times(poweri(T,2),poweri(Y,3)),J),2)))
   assert F('-3.48')<V[0]<=V[1]<F('-.54')


   print('reciprocal interval',tuple(map(str,Y)),tuple(map(str,H)),'scaled gauge curvature',tuple(map(float,V)),flush=True)
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()})
