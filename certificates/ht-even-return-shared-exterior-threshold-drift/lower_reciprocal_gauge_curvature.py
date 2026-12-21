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
 M={}
 for (i,j,k),v in L.items():
  if k:
   assert k%2==0 and i>=1
   M[i-1,j,k-2]=v*F(k,2)
 Lh=deriv(L,1);Phh=deriv(Ph,1)
 records=[(r,(F(1,r),)*2,H) if r in (1,4,5,6) else (r,T,H) for r,T,H in records]
 curry=[]
 vals=[]
 for r,T,H in records:
  if r in (1,4,5,6):
   a,b=H
   # Independent boundary searches, retaining the entire uncertain tube.
   x,y=a,b
   for _ in range(12):
    m=(x+y)/2
    if ctr(P,T,(m,m),Y,B,-1)[0]>0:x=m
    else:y=m
   aa=x
   x,y=a,b
   for _ in range(12):
    m=(x+y)/2
    if ctr(P,T,(m,m),Y,B)[0]>0:y=m
    else:x=m
   H=(aa,y)
  N=ctr(Ph,T,H,Y,B)
  assert min(N[0],ctr(P,T,(H[0],)*2,Y,B,-1)[0],ctr(P,T,(H[1],)*2,Y,B)[0])>0
  X=times(ctr(L,T,H,Y,B),inv(N));vals.append(X)
  print(r,tuple(map(float,X)),flush=True)
  NUM=plus(plus(ctr(M,T,H,Y,B),times(normal(ctr(Lh,T,H,Y,B),-2),X)),times(ctr(Phh,T,H,Y,B),poweri(X,2)))
  Q=times(NUM,inv(N))
  assert F(-1)<Q[0]<=Q[1]<F(6274)
  if r!=1: assert F(4)<Q[0]
  curry.append(Q)
  print('K_u / t:',r,tuple(map(float,Q)),flush=True)
 assert F('.85')<min(q[0] for q in vals)<=max(q[1] for q in vals)<F('8.34')
 print('global curvature/t',float(min(q[0] for q in curry)),float(max(q[1] for q in curry)))
 print('global K',float(min(q[0] for q in vals)),float(max(q[1] for q in vals)))
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze(C,B,s)
