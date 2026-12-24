#!/usr/bin/env python3
from finite_gauge_portable import *
from lower_clipped_earlier_portable import peak,absI
from uniform_upper_earlier_portable import poladd
from second_gauge_count_portable import P0 as early

def analyze(C,B):
 eps=F(1,10**9)
 for k in range(8):
  L=list(C[k])+[Z]*(8-k-len(C[k]));assert not any(L[8-k:])
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate(L[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 P=make(C);Ph=deriv(P,1);Pt=deriv(P,0);Ptt=deriv(Pt,0)
 E=poladd((Ph,1,1),(P,0,-6));Et=deriv(E,0)
 J=poladd((deriv(Ph,1),2,1),(Ph,1,-12),(P,0,42))
 Y=F(0),F(2);XX=F(0),F(0);Zlim=F('3.629'),F('3.865')
 assert min(ctr(P,XX,(Zlim[0],)*2,(0,0),B)[0],ctr(P,XX,(Zlim[1],)*2,(0,0),B,-1)[0])>0
 AA=times(times(Zlim,ctr(Pt,XX,Zlim,Y,B)),inv(ctr(E,XX,Zlim,Y,B,-1)))
 assert F('8.770')<AA[0]<AA[1]<F('23.990')
 print('PASS exact uniform first correction interval (8.770,23.990)',flush=True)
 first=[]
 for l,h,a,b in early[:3]:
  assert l==h
  H=F(a),F(b)+(F(1,16) if l in (1,2) else F(0))
  T=(F(1,l),)*2
  assert min(ctr(P,T,(H[0],)*2,Y,B)[0],ctr(P,T,(H[1],)*2,Y,B,-1)[0],ctr(E,T,H,Y,B,-1)[0])>0
  C2=normal(plus(plus(H,neg(Zlim)),normal(AA,F(-1,l))),l*l)
  L0,U0={1:(-11,6),2:(-22,13),3:(-34,20)}[l]
  assert L0<C2[0]<=C2[1]<U0
  print('PASS early actual r',l,'r² error in signed interval',L0,U0,flush=True)
  first.append(C2)
 records=[(l,h,F(a),F(b)+(F(1,16) if l in (6,8) else F(0))) for l,h,a,b in early[3:-1]]
 coarse=[
  (16,20,'314361/65536'),(20,24,'314361/65536'),(24,32,'314361/65536'),(32,48,'1136171/262144'),(48,64,'1136171/262144'),(64,128,'1074483/262144'),
  (128,256,'1043639/262144'),(256,1024,'1028217/262144'),(1024,0,'1017001/262144')]
 FIXED={(1024, 0): ('1949628749/536870912', '2081840153/536870912'), (256, 1024): ('1956867275/536870912', '1052817799/268435456'), (128, 256): ('1978596873/536870912', '2137280841/536870912'), (64, 128): ('2007573409/536870912', '2200418509/536870912'), (48, 64): ('1032725737/268435456', '1121219977/268435456'), (32, 48): ('263020963/67108864', '2325956393/536870912'), (24, 32): ('545320127/134217728', '602321241/134217728'), (20, 24): ('564575195/134217728', '618825585/134217728'), (16, 20): ('144983351/33554432', '321829255/67108864')}
 records.extend((l,h,*map(F,FIXED[l,h])) for l,h,b in coarse)
 assert records[0][0]==4 and records[-1][1]==0 and all(a[1]==b[0] for a,b in zip(records,records[1:]))
 targets={1024:(25,16),64:(28,21),32:(29,25),16:(29,29),12:(29,33),8:(33,56),4:(37,77)}
 minus=[];plusb=[]; sup_plus=F(0);sup_minus=F(0)
 for l,h,a,b in records[::-1]:
  T=F(1,h) if h else F(0),F(1,l);H=(a,b)
  D=ctr(E,T,H,Y,B,-1); X=ctr(Pt,T,H,Y,B)
  assert min(D[0],X[0],ctr(P,T,(a,a),Y,B)[0],ctr(P,T,(b,b),Y,B,-1)[0])>0
  M=times(times(H,X),inv(D))
  Htt=times(plus(plus(times(H,ctr(Ptt,T,H,Y,B)),normal(times(ctr(Et,T,H,Y,B),M),2)),times(times(ctr(J,T,H,Y,B),inv(H)),poweri(M,2))),inv(D))
  cp=max(F(0),Htt[1]);cm=max(F(0),-Htt[0])
  sup_plus=max(sup_plus,peak(plusb,*T,cp));plusb.append((*T,cp))
  sup_minus=max(sup_minus,peak(minus,*T,cm));minus.append((*T,cm))
  if l in targets:
   v,w=targets[l]
   assert sup_minus<v and sup_plus<w
   print('PASS all r>=',l,'r² error in signed interval',-v,w,flush=True)
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b);C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze(C,B)
