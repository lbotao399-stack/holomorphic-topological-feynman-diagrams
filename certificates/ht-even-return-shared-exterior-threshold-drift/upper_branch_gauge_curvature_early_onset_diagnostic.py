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
 for r in (1,2,3):
  axis=tuple(map(F,s['directedAxisCandidates']['integer'][str(r)][1]))
  for Y in ((F(0),F('0.5')),(axis[0]-F('.15'),axis[0]-F('.05')),axis):
   T=(F(1,r),)*2;H=(F(3),F(24))
   def E(x,k):return ctr(P,T,(x,x),Y,B,k)[0]
   def lim(sign):
    a,b=H
    for _ in range(12):
     m=(a+b)/2; good=E(m,sign)>0
     if (sign==1 and good) or (sign==-1 and not good):a=m
     else:b=m
    return a if sign==1 else b
   H=lim(1),lim(-1)
   def c(Q):return ctr(Q,T,H,Y,B)
   xl=ctr(P,T,(H[0],)*2,Y,B)[0];xu=ctr(P,T,(H[1],)*2,Y,B)[1]
   print(r,'end signs',float(xl),float(xu),flush=True)
   if not xl>0>xu: continue
   N=c(Ph)
   if N[1]>=0:continue
   I=neg(inv(neg(N))); K=times(c(L),I)
   J=times(plus(plus(c(M),times(normal(c(deriv(L,1)),-2),K)),times(c(deriv(Ph,1)),poweri(K,2))),I)
   V=neg(plus(plus((F(1),F(1)),normal(times(times(T,Y),K),3)),normal(times(times(poweri(T,2),poweri(Y,3)),J),2)))


   print('K and Ku/t',tuple(map(float,K)),tuple(map(float,J)))
   print('reciprocal interval',tuple(map(str,Y)),tuple(map(str,H)),'scaled gauge curvature',tuple(map(float,V)),flush=True)
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()})
