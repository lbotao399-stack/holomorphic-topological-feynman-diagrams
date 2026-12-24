#!/usr/bin/env python3
from finite_gauge_portable import *

def absI(Q):return max(map(abs,Q))

def peak(prev,t0,t1,c):
 # ∫_0^t (t−s)upper(s) ds/t²=D/t+G/t²+c/2 on [t0,t1].
 D=sum((k-c)*(b-a) for a,b,k in prev)
 G=-sum((k-c)*(b*b-a*a)/2 for a,b,k in prev)
 cand=[t1] if not t0 else [t0,t1]
 if D and t0<-2*G/D<t1:cand.append(-2*G/D)
 return max(c/2+D/t+G/t**2 for t in cand)

def analyze(C,B,s):
 eps=F(1,10**9)
 for k in range(8):
  L=list(C[k])+[Z]*(8-k-len(C[k]));assert not any(L[8-k:])
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate(L[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 P=make(C);Ph=deriv(P,1);Pt=deriv(P,0)
 L={}
 for (i,j,k),v in P.items():
  if k:
   assert k%2==0 and i>=1
   L[i-1,j,k-2]=v*F(k,2)
 Y=(F(0),F(1,250))
 # On the diagonal y=h, identify h and y before taking Bernstein bounds.
 def diag(Q):
  R={}
  for (i,j,k),v in Q.items():R[i,j+k,0]=R.get((i,j+k,0),Z)+v
  return R
 D0=(0,0)
 def at(Q,T,H,B,sgn=1):return ctr(diag(Q),T,H,D0,B,sgn)
 def br(T,H):
  a,b=H
  for side in (-1,1):
   x,y=a,b
   for _ in range(12):
    m=(x+y)/2;good=at(P,T,(m,m),B,-side)[0]>0
    if (side==-1 and good) or (side==1 and not good):x=m
    else:y=m
   if side==-1:aa=x
   else:bb=y
  return aa,bb
 M={(i-1,j,k-2):v*F(k,2) for (i,j,k),v in L.items() if k}
 Hh=deriv(Ph,1); Lt=deriv(L,0);Lh=deriv(L,1);N_t=deriv(Ph,0)
 def pp(A,B):
  R={}
  for (i,j,k),a in A.items():
   for (I,J,K),b in B.items():
    z=i+I,j+J,k+K; R[z]=R.get(z,Z)+a*b
  return {k:v for k,v in R.items() if v}
 def get(Q):
  R=diag(Q); U=diag(P)
  c={k:v.get('A7',0) for k,v in R.items() if v.get('A7',0)}
  d={k[1] for k in c};assert len(d)==1
  dy=7-d.pop()
  G={(i,dy,0):v.get('A7',0) for (i,j,k),v in U.items() if v.get('A7',0)}
  c={(i,0,0):v for (i,j,k),v in c.items()}
  X=pp(R,G);Y=pp(U,c)
  X={k:X.get(k,Z)-Y.get(k,Z) for k in X.keys()|Y.keys()}
  assert all(not v.get('A7') and not v.get('ERR_7_0') for v in X.values())
  return X,{k:Lin({'UNIT':v}) for k,v in G.items()}
 raw=(Ph,Pt,L,Lt,Lh,M,Hh,N_t)
 eliminated={id(Q):get(Q) for Q in raw}
 B['UNIT']=(F(1),F(1))
 def rr(Q,T,H):
  A,G=eliminated[id(Q)]
  D=ctr(G,T,H,D0,B); assert D[0]>0
  return times(ctr(A,T,H,D0,B),inv(D))
 def compute(T,H,need_diff,inside=False):
  N=rr(Ph,T,H)
  assert -N[1]>0
  if not inside: assert min(at(P,T,(H[0],)*2,B)[0],at(P,T,(H[1],)*2,B,-1)[0])>0
  IN=neg(inv(neg(N)))
  K=times(rr(L,T,H),IN)
  c=plus((1,1),normal(times(times(T,H),K),2))
  S=times(poweri(H,2),c)
  assert K[0]>0
  if not need_diff:return H,normal(times(times(T,poweri(H,3)),K),2)
  HT=times(neg(rr(Pt,T,H)),IN); yp=times(HT,inv(c))
  # Along the entire moving axis: N_y=P_hh+2y*t*L_h;
  # L_y=L_h+2y*t*M.  Differentiate the quotient directly.
  tt=normal(times(T,H),2)
  Ay=plus(rr(Lh,T,H),times(tt,rr(M,T,H)))
  Ny=plus(rr(Hh,T,H),times(tt,rr(Lh,T,H)))
  KD=times(plus(plus(rr(Lt,T,H),times(yp,Ay)),
                    neg(times(K,plus(rr(N_t,T,H),times(yp,Ny))))),IN)
  ST=plus(plus(normal(times(H,yp),2),normal(times(poweri(H,3),K),2)),
          plus(normal(times(times(T,poweri(H,2)),times(yp,K)),6),
               normal(times(times(T,poweri(H,3)),KD),2)))
  return ST
 tubes=[]
 for l,r in [(32,64),(16,32)]:
  T=(F(1,r),F(1,l))
  bands=[]
  for j in range(4):
   TT=tuple(T[0]+(T[1]-T[0])*F(j+i,4) for i in (0,1))
   HH=br(TT,(F('3.625'),F('8')))
   assert at(P,TT,(HH[0],)*2,B)[0]>0>at(P,TT,(HH[1],)*2,B)[1]
   tubes.append((TT,HH))
   for k in range(8):
    H=tuple(HH[0]+(HH[1]-HH[0])*F(k+i,8) for i in (0,1))
    v=at(P,TT,H,B)
    if v[0]>0 or v[1]<0:continue
    Q=compute(TT,H,True,inside=True);bands.append(Q)
  assert bands and F(53)<min(q[0] for q in bands)<=max(q[1] for q in bands)<F(215)
  print(l,r,float(min(q[0] for q in bands)),float(max(q[1] for q in bands)),flush=True)
 tubes.sort()
 assert tubes[0][0][0]==F(1,64) and tubes[-1][0][1]==F(1,16)

 for (U,J),(V,H) in zip(tubes,tubes[1:]):
  assert U[1]==V[0] and max(J[0],H[0])<min(J[1],H[1])
 print('PASS root elimination enclosure, sign only if interval positive')
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze(C,B,s)
