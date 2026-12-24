#!/usr/bin/env python3
"""One fixed-r3 archived high-gauge slab; exact shifted sign."""
from finite_gauge_portable import *

def main(C,B):
 eps=F(1,10**9)
 for k in range(8):
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate((C[k]+[Z]*(8-k))[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 P=make(C); Np=deriv(P,1); Lp={}
 for (i,j,k),v in P.items():
  if k:
   assert i and k%2==0
   Lp[i-1,j,k-2]=v*F(k,2)
 Mp={(i-1,j,k-2):v*F(k,2) for (i,j,k),v in Lp.items() if k}
 T=(F(1,3),)*2; Y=F(0),F(1)
 H=F(4245,512),F(35535,4096) # exact original r3 [0,1] height
 axis=F(53959,8192),F(56149,8192)
 assert Y[1]<axis[0] and H[0]>Y[1]
 D={}
 for (i,j,k),v in P.items():D[i,j+k,0]=D.get((i,j+k,0),Z)+v
 assert ctr(D,T,(axis[0],)*2,(0,0),B)[0]>0>ctr(D,T,(axis[1],)*2,(0,0),B)[1]
 assert ctr(P,T,(H[0],)*2,Y,B)[0]>0>ctr(P,T,(H[1],)*2,Y,B)[1]
 def b(Q):return ctr(Q,T,H,Y,B)
 N=b(Np); assert N[1]<0
 I=neg(inv(neg(N))); K=times(b(Lp),I)
 J=times(plus(plus(b(Mp),times(normal(b(deriv(Lp,1)),-2),K)),
              times(b(deriv(Np,1)),poweri(K,2))),I)
 assert K[0]>F(31,500) and J[0]>-F(21,250)
 m=3*F(31,500)-2*T[1]*Y[1]**2*F(21,250)
 assert m==F(13,100)
 print('PASS exact r=3 y in (0,1]: 3K+2ty^2 J >',m,flush=True)
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(raw)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()})
