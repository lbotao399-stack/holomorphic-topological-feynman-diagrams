#!/usr/bin/env python3
from finite_gauge_portable import *
from uniform_upper_earlier_portable import poladd
from second_gauge_count_portable import P0 as early

def analyze(C,B):
 eps=F(1,10**9)
 for k in range(8):
  L=list(C[k])+[Z]*(8-k-len(C[k]));assert not any(L[8-k:])
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate(L[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 P=make(C);Ph=deriv(P,1);Pt=deriv(P,0);E=poladd((Ph,1,1),(P,0,-6));Z2=deriv(Ph,1)
 L={}
 for (i,j,k),v in P.items():
  if k:
   assert k%2==0 and i>=1
   L[i-1,j,k-2]=v*F(k,2)
 Y=F(0),F(2);XX=F(0),F(0);H0=(F('3.629'),F('3.865'))
 assert min(ctr(P,XX,(H0[0],)*2,(0,0),B)[0],ctr(P,XX,(H0[1],)*2,(0,0),B,-1)[0])>0
 D=ctr(E,XX,H0,(0,0),B,-1)
 K=ctr(Z2,XX,H0,(0,0),B,-1)
 curv=normal(times(times(H0,K),inv(D)),F(1,12))
 assert curv[0]>0
 print('upper abs quadratic coefficient',tuple(map(float,curv)),flush=True)
 # Remove the top limiting coefficient by R(z)=0 before testing the
 # ratio W/(12 z D0), with D0=−z R'(z) and W=−z² R''(z).
 a,b=H0;S=[]
 for i in range(16):S.append((a+(b-a)*F(i,16),a+(b-a)*F(i+1,16)))
 C0=[C[j][0] for j in range(8)]
 d0={(0,j,0):C0[j]*(7-j) for j in range(7)}
 w0={(0,j,0):C0[j]*(42-j*(j-1)) for j in range(7)}
 def gap(l,u):
  Lo=poladd((w0,0,1),(d0,1,-12*l))
  Hi=poladd((w0,0,-1),(d0,1,12*u))
  return min(q for h in S for q in [ctr(Lo,XX,h,(0,0),B)[0],ctr(Hi,XX,h,(0,0),B)[0]])
 assert gap(F('.235'),F('.275'))>0
 print('PASS exact root-conditioned |quadratic curvature coefficient| in (.235,.275)',flush=True)
 R=[]
 records=[(l,h,F(a),F(b)+(F(1,16) if l in (6,8) else F(0))) for l,h,a,b in early[3:-1]]
 coarse=[
  (16,20,'314361/65536'),(20,24,'314361/65536'),(24,32,'314361/65536'),(32,48,'1136171/262144'),(48,64,'1136171/262144'),(64,128,'1074483/262144'),
  (128,256,'1043639/262144'),(256,1024,'1028217/262144'),(1024,0,'1017001/262144')]
 FIXED={(1024, 0): ('1949628749/536870912', '2081840153/536870912'), (256, 1024): ('1956867275/536870912', '1052817799/268435456'), (128, 256): ('1978596873/536870912', '2137280841/536870912'), (64, 128): ('2007573409/536870912', '2200418509/536870912'), (48, 64): ('1032725737/268435456', '1121219977/268435456'), (32, 48): ('263020963/67108864', '2325956393/536870912'), (24, 32): ('545320127/134217728', '602321241/134217728'), (20, 24): ('564575195/134217728', '618825585/134217728'), (16, 20): ('144983351/33554432', '321829255/67108864')}
 records.extend((l,h,*map(F,FIXED[l,h])) for l,h,b in coarse)
 records=[(l,h,F(a),F(b)+(F(1,16) if l in (1,2) else 0)) for l,h,a,b in early[:3]]+records
 for l,h,a,b in records:
  T=(F(0) if h==0 else F(1,h),F(1,l));H=(a,b)
  D=ctr(E,T,H,Y,B,-1)
  U=ctr(L,T,H,Y,B,-1)
  assert D[0]>0
  X=times(times(H,U),inv(D))
  assert X[0]>0
  R.append(X)
  if (l,h)==(1024,0):
   def ab(Q):return max(map(abs,Q))
   M=H[1]*ab(ctr(Pt,T,H,Y,B))/D[0]
   NA=poladd((L,1,-1));DA=poladd((E,0,-1))
   N1=ab(ctr(deriv(NA,0),T,H,Y,B))+M*ab(ctr(deriv(NA,1),T,H,Y,B))
   D1=ab(ctr(deriv(DA,0),T,H,Y,B))+M*ab(ctr(deriv(DA,1),T,H,Y,B))
   K=N1/D[0]+X[1]*D1/D[0]
   assert K<64
   print('uniform t derivative bound for r>=1024',float(K),flush=True)
 assert F('.026')<min(q[0] for q in R)<=max(q[1] for q in R)<F('.975')
 print('PASS all finite r, y in [0,2], |reciprocal squared response| in (.026,.975)')
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes();assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b);C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze(C,B)
