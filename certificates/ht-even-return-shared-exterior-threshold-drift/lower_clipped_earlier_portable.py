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
 Ptt=deriv(Pt,0);Pth=deriv(Pt,1);Phh=deriv(Ph,1)
 Y=F(0),F(1,250)
 D=s['directedAxisCandidates']; K={}; Hcert={}
 cells=dict(D['cells'])
 assert cells.pop('50:inf')
 fixed={'50:80':('300309/81920000','1561/409600'), '80:128':('307129/81920000','63287/16384000'),
        '128:256':('155693/40960000','40037/10240000'), '256:inf':('314939/81920000','324443/81920000')}
 for name in fixed:cells[name]=None
 for cell,boxes in cells.items():
  a,b=cell.split(':');l=int(a);h=int(b) if b!='inf' else 0
  T=F(1,h) if h else F(0),F(1,l)
  if boxes is None:H=tuple(map(F,fixed[cell]))
  else:
   L,U=map(F,boxes[0]);H=L-F(1,32768),U+F(1,32768)
  N=ctr(Ph,T,H,Y,B);X=ctr(Pt,T,H,Y,B)
  assert min(N[0],X[0],ctr(P,T,(H[0],)*2,Y,B,-1)[0],ctr(P,T,(H[1],)*2,Y,B)[0])>0
  Hcert[l,h]=H
  m=times(X,inv(N))
  G=plus(plus(ctr(Ptt,T,H,Y,B),times(normal(ctr(Pth,T,H,Y,B),-2),m)),times(ctr(Phh,T,H,Y,B),poweri(m,2)))
  DD=times(neg(G),inv(N))
  c=absI(DD)

  K[l,h]=c
 W=sorted(K)
 assert W[0][0]==4 and W[-1][1]==0 and all(a[1]==b[0] for a,b in zip(W,W[1:]))
 for M,N in zip(W,W[1:]):
  a,b=Hcert[M],Hcert[N];assert max(a[0],b[0])<min(a[1],b[1])
 Zlim=(F('.003885'),F('.003962'));XX=(F(0),)*2
 assert ctr(P,XX,(Zlim[0],)*2,(0,0),B,-1)[0]>0
 assert ctr(P,XX,(Zlim[1],)*2,(0,0),B)[0]>0
 Aabs=times(ctr(Pt,XX,Zlim,Y,B),inv(ctr(Ph,XX,Zlim,(0,0),B)))
 assert F('.010807')<Aabs[0]<=Aabs[1]<F('.013801')
 for r,cap in [(1,F('.012')),(2,F('.021')),(3,F('.028'))]:
  l,u=map(F,D['integer'][str(r)][0]);H=(l-F(1,32768),u+F(1,32768));T=(F(1,r),)*2
  assert min(ctr(P,T,(H[0],)*2,Y,B,-1)[0],ctr(P,T,(H[1],)*2,Y,B)[0],ctr(Ph,T,H,Y,B)[0])>0
  R2=normal(plus(plus(H,neg(Zlim)),normal(Aabs,F(1,r))),r*r)
  assert absI(R2)<cap
  print('PASS actual early r',r,'r² scaled error cap',str(cap))
 targets={256:F('.318'),50:F('.372'),32:F('.411'),16:F('.470'),4:F('.471')}
 done=[]; sup=F(0)
 for l,h in W[::-1]:
  a,b=F(1,h) if h else F(0),F(1,l)
  c=K[l,h]
  sup=max(sup,peak(done,a,b,c))
  if l in targets:
   assert sup<targets[l]
   print('PASS all r>=',l,'uniform lower clip error cap/r²',str(targets[l]), 'exact control approx',float(sup),flush=True)
  done.append((a,b,c))
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze(C,B,s)
