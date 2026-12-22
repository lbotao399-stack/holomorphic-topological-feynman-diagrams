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
 # Factor each exact elimination before evaluating.  A7 and
 # ERR_7_0 have identical multipliers; deleting both is legitimate
 # in G Q - Q_7 P as the two resulting terms cancel identically.
 def separate(Q):
  a={};c={}
  for k,v in Q.items():
   z=v.get('A7',0)
   assert z==v.get('ERR_7_0',0)
   if z:a[k]=Aff(z)
   v={n:w for n,w in v.items() if n not in ('A7','ERR_7_0')}
   if v:c[k]=sum((w*Co[n] for n,w in v.items()),Aff())
  return a,c
 GA, PC=separate(P)
 forms=[separate(Q) for Q in Qs]
 # Fixed-r2 remaining archived high gauge only. For y<=3, inherit exact archived
 # parent heights. For y>=3, reconstruct the archived interior
 # bracket verbatim before any additional narrowing.
 j=int(sys.argv[2]); assert 0<=j<6
 T=(F(1,2),)*2; t=Aff(F(1,2))
 cuts=[F(k,2) for k in range(4,7)]+[F(k,4) for k in range(13,17)]
 assert cuts[0]==2 and cuts[-1]==4
 Y=cuts[j],cuts[j+1]
 Hs=[(F(10527,1024),F(44439,4096)),(F(41583,4096),F(44019,4096))]
 before=(F(42549,4096),F(22503,2048))
 assert max(before[0],Hs[0][0])<min(before[1],Hs[0][1])
 def fval(h,sign=1):return ctr(P,T,(h,h),Y,B,sign)
 if j<2:
  big=Hs[j]
 else:
  def br(sign):
   a,b=F(3),F(24)
   for _ in range(14):
    h=(a+b)/2; good=fval(h,sign)[0]>0
    if (sign==1 and good) or (sign==-1 and not good):a=h
    else:b=h
   return a if sign==1 else b
  big=br(1),br(-1)
 assert fval(big[0])[0]>0>fval(big[1])[1]
 assert ctr(N,T,big,Y,B)[1]<0
 def tight(sign):
  a,b=big
  for _ in range(9):
   h=(a+b)/2; good=fval(h,sign)[0]>0
   if (sign==1 and good) or (sign==-1 and not good):a=h
   else:b=h
  return a if sign==1 else b
 H=(tight(1),tight(-1))
 assert big[0]<=H[0]<H[1]<=big[1] and fval(H[0])[0]>0>fval(H[1])[1]
 X=1/H[1],1/H[0]
 stage=sys.argv[3]
 assert stage in ('guards','shifted')
 print('exact archived and tightened tube',j,tuple(map(str,big)),tuple(map(str,H)),flush=True)
 if stage=='guards':
  assert H[0]>Y[1] and Y[1]<F(15901,2048)
  assert ctr(D,T,(F(15901,2048),)*2,(0,0),B)[0]>0>ctr(D,T,(F(66319,8192),)*2,(0,0),B)[1]
  assert G=={(i,7-k,k):v*comb(7,k)
             for k,m in MU.items() for i,v in enumerate(m) if v}
  assert MU[0]==[F(1)] and MU[2]==[F(0),F(1,6)]
  assert MU[4]==[F(0),F(0),F(1,12),-F(1,60)]
  assert MU[6]==[F(0),F(0),F(0),F(5,72),-F(1,24),F(1,126)]
  assert F(1,12)-T[1]/60>0 and F(5,72)-T[1]/24>0
  print('archived same-root high-gauge guards passed',j,flush=True)
  return
 out=[]
 for i in range(24):
  a,b=X; XX=a+(b-a)*F(i,24),a+(b-a)*F(i+1,24)
  x=Aff.unit('X',XX); y=Aff.unit('Y',Y); p=y*x
  tp=[Aff(1)];xp=[Aff(1)];pp=[Aff(1)]
  for _ in range(16):tp.append(tp[-1]*t);xp.append(xp[-1]*x);pp.append(pp[-1]*p)
  def E(Q,n):
   assert all(0<=n-i-j<=16 for k,i,j in Q)
   return sum((v*tp[k]*xp[n-i-j]*pp[j] for (k,i,j),v in Q.items()),Aff())
  g=E(GA,7); f=E(PC,7)
  uu=(f+(Co['A7']+Co['ERR_7_0'])*g).box()
  if uu[0]>0 or uu[1]<0:continue
  d,l,m,l1,d1=(g*E(Q0,n)-E(QA,n)*f
               for (QA,Q0),n in zip(forms,(6,5,3,4,5)))
  sh=3*l*d*d+2*t*pp[2]*(m*d*d-2*l1*l*d+d1*l*l)
  den=neg(d.box()); assert den[0]>0
  out.append(times(sh.box(),inv(poweri(den,3))))
 assert out
 lower,upper=min(q[0] for q in out),max(q[1] for q in out)
 print(j,tuple(map(str,Y)),len(out),tuple(map(float,(lower,upper))),flush=True)
 assert lower<=upper<0
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()},s)
