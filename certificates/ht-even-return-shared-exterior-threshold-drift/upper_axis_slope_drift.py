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
 def compute(T,H,need_diff):
  N=at(Ph,T,H,B)
  assert min(-N[1],at(P,T,(H[0],)*2,B)[0],at(P,T,(H[1],)*2,B,-1)[0])>0
  IN=neg(inv(neg(N)))
  K=times(at(L,T,H,B),IN)
  c=plus((1,1),normal(times(times(T,H),K),2))
  S=times(poweri(H,2),c)
  assert K[0]>0
  if not need_diff:return H,normal(times(times(T,poweri(H,3)),K),2)
  HT=times(neg(at(Pt,T,H,B)),IN); yp=times(HT,inv(c))
  # Along the entire moving axis: N_y=P_hh+2y*t*L_h;
  # L_y=L_h+2y*t*M.  Differentiate the quotient directly.
  tt=normal(times(T,H),2)
  Ay=plus(at(Lh,T,H,B),times(tt,at(M,T,H,B)))
  Ny=plus(at(Hh,T,H,B),times(tt,at(Lh,T,H,B)))
  KD=times(plus(plus(at(Lt,T,H,B),times(yp,Ay)),
                    neg(times(K,plus(at(N_t,T,H,B),times(yp,Ny))))),IN)
  ST=plus(plus(normal(times(H,yp),2),normal(times(poweri(H,3),K),2)),
          plus(normal(times(times(T,poweri(H,2)),times(yp,K)),6),
               normal(times(times(T,poweri(H,3)),KD),2)))
  return ST
 for r in (512,):
  T=(F(0),F(1,r)); H=br(T,(F('3.625'),F('4.1')))
  Q=compute(T,H,True)
  assert F(5)<Q[0]<=Q[1]<F(333)
  print(r,tuple(map(float,H)),tuple(map(float,Q)),flush=True)
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze(C,B,s)
