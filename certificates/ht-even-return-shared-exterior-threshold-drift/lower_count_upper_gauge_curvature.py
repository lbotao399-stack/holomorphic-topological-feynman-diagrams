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
 yc=list(map(F,['0','1','2','3','3.6','4.4']))
 frozen=[[(8491,9195),(8447,9173),(8359,9118),(8282,9019),(8172,8953)],[(8359,9019),(8315,8997),(8238,8953),(8172,8865),(8073,8799)]]
 slabs=[]
 for (r0,r1),tubes in zip([(24,28),(28,32)],frozen):
  T=F(1,r1),F(1,r0); X=(0,0)
  assert ctr(D,T,(F('3.625'),)*2,X,B)[0]>0>ctr(D,T,(yc[-1],)*2,X,B)[1]
  row=[]
  for l,u,(v,w) in zip(yc,yc[1:],tubes):
   Y=l,u
   H=F(v,2048),F(w,2048)
   assert ctr(P,T,(H[0],)*2,Y,B)[0]>0>ctr(P,T,(H[1],)*2,Y,B)[1]
   def c(Q):return ctr(Q,T,H,Y,B)
   N=c(Ph); assert N[1]<0
   I=neg(inv(neg(N))); K=times(c(L),I)
   J=times(plus(plus(c(M),times(normal(c(deriv(L,1)),-2),K)),times(c(deriv(Ph,1)),poweri(K,2))),I)
   V=neg(plus(plus((F(1),F(1)),normal(times(times(T,Y),K),3)),normal(times(times(poweri(T,2),poweri(Y,3)),J),2)))
   print(r0,r1,l,u,tuple(map(str,H)),tuple(map(float,V)),flush=True)
   assert F(-6)<V[0]<=V[1]<F(-19,1000)
   row.append(H)
  assert row[-1][1]<yc[-1]
  assert all(max(U[0],V[0])<min(U[1],V[1]) for U,V in zip(row,row[1:]))
  slabs.append(row)
 assert all(max(U[0],V[0])<min(U[1],V[1]) for U,V in zip(*slabs))
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()})
