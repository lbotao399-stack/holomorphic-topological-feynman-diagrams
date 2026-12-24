#!/usr/bin/env python3
from finite_gauge_portable import *

def absI(q):return max(abs(v) for v in q)
def analyze_limit(C,B,tmax=F(1,65536)):
 eps=F(1,10**9)
 for k in range(8):
  E=list(C[k])+[Z]*(8-k-len(C[k]));assert not any(E[8-k:])
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate(E[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 P=make(C); Ph=deriv(P,1);Pt=deriv(P,0)
 Phh=deriv(Ph,1);Pht=deriv(Ph,0);Ptt=deriv(Pt,0)
 for tag,s,H,Y,T in [
 ('virtual-low',1,(F(3,1000),F(41,10000)),(F(0),F(2)),(F(0),tmax)),
 ('physical-low',1,(F(1191,327680),F(327,81920)),(F(0),F(1,250)),(F(0),F(1,50))),
 ('high',-1,(F('3.630'),F('3.868')),(F(0),F(2)),(F(0),tmax))]:
  A=ctr(P,T,(H[0],)*2,Y,B,-s);O=ctr(P,T,(H[1],)*2,Y,B,s);D=ctr(Ph,T,H,Y,B,s)
  print(tag,'left,right,derivative sign margin',*[float(q[0]) for q in (A,O,D)],flush=True)
  assert min(A[0],O[0],D[0])>0
  R=ctr(Pt,T,H,Y,B); Hh=ctr(Phh,T,H,Y,B);Ht=ctr(Pht,T,H,Y,B);Tt=ctr(Ptt,T,H,Y,B)
  M=absI(R)/D[0]
  K=(absI(Tt)+2*absI(Ht)*M+absI(Hh)*M*M)/(2*D[0])
  print(tag,'uniform derivative/M2',float(M),float(K),'raw intervals',[tuple(map(float,q)) for q in (R,Hh,Ht,Tt)],flush=True)
  # Uniform sign of leading A(y) on full y∈[0,2], at t=0 on h enclosure.
  # Can isolate sharper limiting h directly through the exact signs at rational endpoints.
  X=(F(0),F(0));L=(F('0.003885'),F('0.003962')) if tag!='high' else (F('3.629'),F('3.865'))
  l=ctr(P,X,(L[0],)*2,(0,0),B,-s);u=ctr(P,X,(L[1],)*2,(0,0),B,s)
  assert min(l[0],u[0])>0
  num=ctr(Pt,X,L,Y,B);den=ctr(Ph,X,L,(0,0),B,s)
  assert num[0]>0 and den[0]>0
  a=times(num,inv(den))
  cap,amin,amax={'virtual-low':('65871','.010807','30.253'),'physical-low':('2.825','.010807','.013801'),'high':('7846','6.891','36.432')}[tag]
  assert K<F(cap) and F(amin)<a[0]<=a[1]<F(amax)
  print(tag,'PASS exact error cap/r²',cap,'absolute first correction',amin,amax,flush=True)
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze_limit(C,B)
