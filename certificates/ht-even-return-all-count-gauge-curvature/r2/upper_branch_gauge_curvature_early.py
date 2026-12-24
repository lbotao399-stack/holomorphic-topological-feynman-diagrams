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
 tabs=[
 [('35061/2048','37035/2048'),('2169/128','73839/4096'),('34431/2048','36573/2048'),('34095/2048','36321/2048')],
 [('43137/4096','45195/4096'),('42549/4096','22503/2048'),('10527/1024','44439/4096'),('41583/4096','44019/4096')],
 [('4245/512','35535/4096'),('33477/4096','35367/4096'),('33099/4096','34905/4096'),('32637/4096','8637/1024')]]
 Ycuts=list(map(F,[0,1,2,'5/2',3])); D={}
 for (i,j,k),v in P.items():D[i,j+k,0]=D.get((i,j+k,0),Z)+v
 for r in (1,2,3):
  T=(F(1,r),)*2
  axis=tuple(map(F,s['directedAxisCandidates']['integer'][str(r)][1]))
  assert axis[0]>3 and ctr(D,T,(axis[0],)*2,(0,0),B)[0]>0>ctr(D,T,(axis[1],)*2,(0,0),B)[1]
  Hs=[tuple(map(F,v)) for v in tabs[r-1]]
  assert all(max(A[0],B0[0])<min(A[1],B0[1]) for A,B0 in zip(Hs,Hs[1:]))
  for a,b,H in zip(Ycuts,Ycuts[1:],Hs):
   Y=(a,b)
   def c(Q):return ctr(Q,T,H,Y,B)
   xl=ctr(P,T,(H[0],)*2,Y,B)[0];xu=ctr(P,T,(H[1],)*2,Y,B)[1]
   print(r,'end signs',float(xl),float(xu),flush=True)
   assert xl>0>xu
   N=c(Ph)
   assert N[1]<0
   I=neg(inv(neg(N))); K=times(c(L),I)
   J=times(plus(plus(c(M),times(normal(c(deriv(L,1)),-2),K)),times(c(deriv(Ph,1)),poweri(K,2))),I)
   V=neg(plus(plus((F(1),F(1)),normal(times(times(T,Y),K),3)),normal(times(times(poweri(T,2),poweri(Y,3)),J),2)))


   assert F('-5.13')<V[0]<=V[1]<F('-.14')
   print('K and Ku/t',tuple(map(float,K)),tuple(map(float,J)))
   print('reciprocal interval',tuple(map(str,Y)),tuple(map(str,H)),'scaled gauge curvature',tuple(map(float,V)),flush=True)
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()})
