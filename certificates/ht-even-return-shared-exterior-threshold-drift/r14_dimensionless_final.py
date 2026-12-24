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
 T=(F(1,14),)*2;t=Aff(F(1,14))
 scale=F(97,96)**2
 H=(scale*F(1056,256),scale*F(1210,256)); cap=F(99,20)
 # Candidate previous tube at y=19/4; overlap only, not yet a root proof.
 seam=(scale*F(1056,256),scale*F(1224,256))
 assert max(seam[0],H[0])<min(seam[1],H[1])
 # If cap lies inside H, the negative diagonal sign and unique
 # downward root crossing put the actual root below cap as well.
 assert H[0]<cap
 a=F(29,8)
 caplo=ctr(D,T,(a,a),(0,0),B)[0]
 caphi=ctr(D,T,(cap,cap),(0,0),B)[1]
 # A root-connected height track with a terminal downward crossing
 # lies below h=cap if cap is in H and D(cap)<0, or if cap>=H_upper.
 assert caplo>0>caphi
 print('exact diagonal sign guards passed at',str(a),str(cap),flush=True)
 for Y in [(F(97,20),F(49,10)),(F(49,10),cap)]:
  assert ctr(P,T,(H[0],)*2,Y,B)[0]>0>ctr(P,T,(H[1],)*2,Y,B)[1]
  assert ctr({k:Lin({'UNIT':v}) for k,v in G.items()},T,H,Y,B|{'UNIT':(1,1)})[0]>0
  # Eight height intervals shrink the nonlinear affine remainder.
  out=[]
  for i in range(8):
   a,b=H;HH=a+(b-a)*F(i,8),a+(b-a)*F(i+1,8)
   Q=ctr(P,T,HH,Y,B)
   if Q[0]>0 or Q[1]<0:continue
   # x=1/h, p=y/h. On this box we allow p>1 too, so
   # continuation through the actual onset is not assumed away.
   x=Aff.unit('X',(1/HH[1],1/HH[0]))
   p=Aff.unit('P',(Y[0]/HH[1],Y[1]/HH[0]))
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
  print(tuple(map(str,Y)),len(out),tuple(map(float,(lower,upper))),flush=True)
  assert lower<=upper<0
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()},s)
