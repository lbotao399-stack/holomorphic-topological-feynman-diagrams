#!/usr/bin/env python3
from finite_gauge_portable import *
def main(C,B):
 e=F(1,10**9)
 for k in range(8):
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate((C[k]+[Z]*(8-k))[:8-k])]
 B.update({f'ERR_{k}_{j}':(-e,e) for k in range(8) for j in range(8-k)})
 R={(0,k,0):C[k][0] for k in range(8)}
 S={(0,k,0):C[k][1] for k in range(7)}
 D={(0,k,0):C[k][0]*(7-k) for k in range(7)} # -z R' on R(z)=0.
 X=(F(0),F(0)); H0=(F('3.629'),F('3.865'))
 assert ctr(R,X,(H0[0],)*2,X,B)[0]>0>ctr(R,X,(H0[1],)*2,X,B)[1]
 assert ctr(deriv(R,1),X,H0,X,B)[1]<0
 W={(0,j+2,0):2*v for (i,j,k),v in S.items()}
 vals=[]
 for j in range(16):
  a,b=H0;H=(a+(b-a)*F(j,16),a+(b-a)*F(j+1,16))
  vals.append(times(ctr(W,X,H,X,B),inv(ctr(D,X,H,X,B))))
 A=min(q[0] for q in vals); Bmax=max(q[1] for q in vals)
 assert F(100)<A<=Bmax<F(127)
 print('root-conditioned first pure jet axis coefficient',float(A),float(Bmax))
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()})
