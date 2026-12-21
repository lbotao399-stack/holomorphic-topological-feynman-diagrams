#!/usr/bin/env python3
from finite_gauge_portable import *
from uniform_gauge_limit_portable import absI

def poladd(*items):
 D={}
 for P,dh,f in items:
  for (i,j,k),v in P.items():D[i,j+dh,k]=D.get((i,j+dh,k),Z)+f*v
 return {k:v for k,v in D.items() if v}

def analyze(C,B):
 eps=F(1,10**9)
 for k in range(8):
  L=list(C[k])+[Z]*(8-k-len(C[k]));assert not any(L[8-k:])
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate(L[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 P=make(C);Ph=deriv(P,1);Pt=deriv(P,0);Ptt=deriv(Pt,0)
 E=poladd((Ph,1,1),(P,0,-6));Et=deriv(E,0)
 J=poladd((deriv(Ph,1),2,1),(Ph,1,-12),(P,0,42))
 Y=F(0),F(2)
 for r,upper,cap in [
 (16,'314361/65536',1531), (32,'1136171/262144',210),
 (64,'1074483/262144',79), (128,'1043639/262144',50),
 (256,'1028217/262144',40), (1024,'1017001/262144',34)]:
  T=(F(0),F(1,r));H=(F(1859,512),F(upper))
  left=ctr(P,T,(H[0],)*2,Y,B)[0]
  right=ctr(P,T,(H[1],)*2,Y,B,-1)[0]
  assert min(left,right)>0
  b=ctr(E,T,H,Y,B,-1)
  assert b[0]>0
  X=ctr(Pt,T,H,Y,B);U=ctr(Ptt,T,H,Y,B);V=ctr(Et,T,H,Y,B);W=ctr(J,T,H,Y,B)
  M=H[1]*absI(X)/b[0]
  K=(H[1]*absI(U)+2*absI(V)*M+absI(W)/H[0]*M*M)/(2*b[0])
  assert K<cap
  print('PASS all r>=',r,'h in',list(map(str,H)),'positive height signs',float(left),float(right),'negative E magnitude',float(b[0]),'remainder cap/r²',cap,flush=True)
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze(C,B)
