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
 D=s['directedAxisCandidates']; cells=dict(D['cells'])
 assert cells.pop('50:inf')
 fixed={'50:80':('300309/81920000','1561/409600'), '80:128':('307129/81920000','63287/16384000'),
        '128:256':('155693/40960000','40037/10240000'), '256:inf':('314939/81920000','324443/81920000')}
 records=[]
 for cell,boxes in (cells|{key:None for key in fixed}).items():
  a,b=cell.split(':');l=int(a);h=int(b) if b!='inf' else 0
  T=(F(1,h) if h else F(0),F(1,l))
  H=tuple(map(F,fixed[cell])) if boxes is None else (F(boxes[0][0])-F(1,32768),F(boxes[0][1])+F(1,32768))
  records.append((l,T,H))
 for r in [1,2,3]:
  l,u=map(F,D['integer'][str(r)][0]);records.append((r,(F(1,r),)*2,(l-F(1,32768),u+F(1,32768))))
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
    m=(x+y)/2;good=at(P,T,(m,m),B,side)[0]>0
    if (side==-1 and good) or (side==1 and not good):x=m
    else:y=m
   if side==-1:aa=x
   else:bb=y
  return aa,bb
 M={(i-1,j,k-2):v*F(k,2) for (i,j,k),v in L.items() if k}
 Hh=deriv(Ph,1); Lt=deriv(L,0);Lh=deriv(L,1);N_t=deriv(Ph,0)
 def compute(T,H,need_diff):
  N=at(Ph,T,H,B)
  assert min(N[0],at(P,T,(H[0],)*2,B,-1)[0],at(P,T,(H[1],)*2,B)[0])>0
  K=times(at(L,T,H,B),inv(N))
  c=plus((1,1),normal(times(times(T,H),K),2))
  S=times(poweri(H,2),c)
  assert K[0]>0
  if not need_diff:return H,normal(times(times(T,poweri(H,3)),K),2)
  HT=times(neg(at(Pt,T,H,B)),inv(N)); yp=times(HT,inv(c))
  # Along the entire moving axis: N_y=P_hh+2y*t*L_h;
  # L_y=L_h+2y*t*M.  Differentiate the quotient directly.
  tt=normal(times(T,H),2)
  Ay=plus(at(Lh,T,H,B),times(tt,at(M,T,H,B)))
  Ny=plus(at(Hh,T,H,B),times(tt,at(Lh,T,H,B)))
  KD=times(plus(plus(at(Lt,T,H,B),times(yp,Ay)),
                    neg(times(K,plus(at(N_t,T,H,B),times(yp,Ny))))),inv(N))
  ST=plus(plus(normal(times(H,yp),2),normal(times(poweri(H,3),K),2)),
          plus(normal(times(times(T,poweri(H,2)),times(yp,K)),6),
               normal(times(times(T,poweri(H,3)),KD),2)))
  return ST
 early={}; cert=[]
 for r,T,H in records:
  if T[0]==T[1] or r==4:
   X=(F(1,r),)*2
   early[r]=compute(X,br(X,H),False)
  if T[0]==T[1]:continue
  Q=compute(T,H,True)
  if Q[1]>=0:
   Q=compute(T,br(T,H),True)
  assert -F(16,100000)<Q[0]<=Q[1]<-F(4,10000000)
  cert.append((T,H))
  print(r,tuple(map(float,Q)),flush=True)
 cert.sort()
 assert cert[0][0][0]==0 and cert[-1][0][1]==F(1,4)
 for (a,A),(b,BH) in zip(cert,cert[1:]):
  assert a[1]==b[0] and max(A[0],BH[0])<min(A[1],BH[1])
 for r in range(1,4):
  A,J=early[r]
  H,K=early[r+1]
  # Leading shared axis motion is factored before the small gauge response.
  geom=times(plus(H,neg(A)),plus(H,A))
  dd=plus(geom,plus(K,neg(J)))
  assert F(4,10**7)<dd[0]*r*(r+1)<=dd[1]*r*(r+1)<F(16,10**5)
  print('early factored gap',r,tuple(map(float,dd)),flush=True)
 print('PASS all count slope drift, shared box and exact outward signs')
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze(C,B,s)
