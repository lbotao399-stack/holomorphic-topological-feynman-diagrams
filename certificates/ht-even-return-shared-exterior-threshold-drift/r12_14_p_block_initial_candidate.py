#!/usr/bin/env python3
from finite_gauge_portable import *
from second_entry_onset_portable import Aff
def product(A,B):
 P={}
 for (i,j,k),a in A.items():
  for (u,v,w),b in B.items():P[i+u,j+v,k+w]=P.get((i+u,j+v,k+w),Z)+a*b
 return P
def main(C,B,s):
 e=F(1,10**9)
 for k in range(8):C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate((C[k]+[Z]*(8-k))[:8-k])]
 B.update({f'ERR_{k}_{j}':(-e,e) for k in range(8) for j in range(8-k)})
 P=make(C); N=deriv(P,1); L={}
 for (i,j,k),v in P.items():
  if k:L[i-1,j,k-2]=v*F(k,2)
 M={(i-1,j,k-2):v*F(k,2) for (i,j,k),v in L.items() if k}
 Qs=(N,L,M,deriv(L,1),deriv(N,1))
 Co={k:Aff.unit(k,v) for k,v in B.items()}
 D={}
 for (i,j,k),v in P.items():D[i,j+k,0]=D.get((i,j+k,0),Z)+v
 G={a:v['A7'] for a,v in P.items() if v.get('A7')}
 def reduce(Q):
  U={k:v['A7'] for k,v in Q.items() if v.get('A7')}
  a,b=product(Q,G),product(P,U)
  out={k:a.get(k,Z)-b.get(k,Z) for k in a.keys()|b.keys()}
  assert all(not v.get('A7') and not v.get('ERR_7_0') for v in out.values())
  return {x:sum((a*Co[k] for k,a in v.items()),Aff()) for x,v in out.items() if v}
 forms=[reduce(Q) for Q in Qs]
 # These are initial p cells, not an onset certificate.
 T=(F(1,14),F(1,12)); t=Aff.unit('T',T)
 def xf(Q,n):return {(i,n-j-k,k):v for (i,j,k),v in Q.items()}
 U=xf(P,7); UX=deriv(U,1)
 GX=xf({k:Lin({'UNIT':v}) for k,v in G.items()},7)
 X=(F(193,1000),F(29,125))
 for j,P0 in enumerate([(F(0),F(1,8)),(F(1,8),F(1,4))]):
  if len(sys.argv)>2 and j!=int(sys.argv[2]):continue
  lo=ctr(U,T,(X[0],)*2,P0,B)[1]
  hi=ctr(U,T,(X[1],)*2,P0,B)[0]
  assert lo<0<hi
  assert ctr(UX,T,X,P0,B)[0]>0
  assert ctr(GX,T,X,P0,B|{'UNIT':(1,1)})[0]>0
  out=[]
  for i in range(8):
   a,b=X; XX=a+(b-a)*F(i,8),a+(b-a)*F(i+1,8)
   Q=ctr(U,T,XX,P0,B)
   if Q[0]>0 or Q[1]<0:continue
   x=Aff.unit('X',XX); p=Aff.unit('P',P0)
   tp=[Aff(1)];xp=[Aff(1)];pp=[Aff(1)]
   for _ in range(16):tp.append(tp[-1]*t);xp.append(xp[-1]*x);pp.append(pp[-1]*p)
   def E(Q,n):
    assert all(0<=n-i-j<=16 for k,i,j in Q)
    return sum((v*tp[k]*xp[n-i-j]*pp[j] for (k,i,j),v in Q.items()),Aff())
   d,l,m,l1,d1=(E(Q,n) for Q,n in zip(forms,(13,12,10,11,12)))
   cub=d*d*d+3*t*p*l*d*d+2*t*t*pp[3]*(m*d*d-2*l1*l*d+d1*l*l)
   den=neg(d.box());assert den[0]>0
   out.append(times(cub.box(),inv(poweri(den,3))))
  assert out
  lower,upper=min(q[0] for q in out),max(q[1] for q in out)
  print(j,tuple(map(str,P0)),len(out),tuple(map(float,(lower,upper))),flush=True)
  assert lower<=upper<0
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()},s)
