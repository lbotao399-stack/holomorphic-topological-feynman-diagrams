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
  if k:
   assert k%2==0 and i>=1
   L[i-1,j,k-2]=v*F(k,2)
 assert all(k%2==0 and (not k or i>=1) for i,j,k in L)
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
 # Affine predictor w=x+t/4+1/120, with exact signs checked
 # in (t,u,p). Physical claims concern integer counts 4 and 5.
 j=int(sys.argv[2]); assert 13<=j<=19
 ts=tuple(F(k,80) for k in range(16,21))
 onset_shift=F(1,4*j)+F(1,120)
 data=((F(18167,4096),F(38269,8192)),(F(8971,2048),F(37819,8192)),
       (F(35509,8192),F(37429,8192)),(F(8791,2048),F(9271,2048)),
       (F(2179,512),F(2299,512)),(F(17297,4096),F(18257,4096)),(F(16967,4096),F(18257,4096)))
 yl,yh=data[j-13]
 wa,wb=1/yh+onset_shift,1/yl+onset_shift
 charts=(('first',F(0),F(1,4),F(187,1000),F(258,1000)),
         ('second',F(1,4),F(1,2),F(190,1000),F(261,1000)),
         ('third0',F(1,2),F(5,8),F(199,1000),F(266,1000)),
         ('third1',F(5,8),F(3,4),F(209,1000),F(271,1000)),
         ('final0',F(3,4),F(7,8),F(218,1000),F(276,1000)),
         ('final1',F(7,8),F(31,32),F(224,1000),F(280,1000)),
         ('onset',F(31,32),F(1),wa-F(1,256),wb+F(1,256)))
 assert charts[0][1]==0 and charts[-1][2]==1
 assert all(a[2]==b[1] and max(a[3],b[3])<min(a[4],b[4]) for a,b in zip(charts,charts[1:]))
 tiles=[]
 for k,pl,ph,xl,xh in charts:
  for i in range(8):
   lo=pl*pl+(ph*ph-pl*pl)*F(i,8)
   hi=pl*pl+(ph*ph-pl*pl)*F(i+1,8)
   tiles.append((k,lo,hi,xl,xh))
 assert tiles[0][1]==0 and tiles[-1][2]==1 and all(a[2]==b[1] for a,b in zip(tiles,tiles[1:]))
 assert ts[0]==F(1,5)
 T=(F(1,j),)*2; t=Aff(F(1,j)); shift=F(1,4*j)+F(1,120)
 def xf(Q,n):
  out={}
  for (i,j,k),v in Q.items():
   m=n-j-k
   assert m>=0
   # x = w - t/4 - 1/120.
   for a in range(m+1):
    for b in range(m-a+1):
     c=m-a-b
     e=(i+b,a,k)
     out[e]=out.get(e,Z)+v*(comb(m,a)*comb(m-a,b)*F(-1,4)**b*F(-1,120)**c)
  return {q:v for q,v in out.items() if v}
 stage=sys.argv[3]
 assert stage in ('guards','cubic')
 Up=xf(P,7)
 assert all(k%2==0 for i,j,k in Up)
 U={(i,j,k//2):v for (i,j,k),v in Up.items()}
 for Q in (GA,PC,*(g for pair in forms for g in pair)):
  assert all(k%2==0 for i,j,k in Q)
 if stage=='guards':
  # All even moments in G/h^7 have nonnegative coefficients
  # after grouping the explicit t factor; the unit term is 1.
  assert MU[0]==[F(1)] and MU[2]==[F(0),F(1,6)]
  assert MU[4]==[F(0),F(0),F(1,12),-F(1,60)]
  assert MU[6]==[F(0),F(0),F(0),F(5,72),-F(1,24),F(1,126)]
  assert F(1,12)-T[1]/60>0 and F(5,72)-T[1]/24>0
  assert G=={(i,7-k,k):v*comb(7,k)
             for k,m in MU.items() for i,v in enumerate(m) if v}
  def control_rows(R,X,Y):
   n=[max(q[i] for q in R) for i in range(3)]
   dt,dx,dp=[one(m,S) for m,S in zip(n,(T,X,Y))]
   for tt in dt:
    A={}
    for (i,j,k),w in R.items():
     if tt[i]: A[j,k]=A.get((j,k),Z)+w*tt[i]
    for pp in dp:
     V={}
     for (j,k),w in A.items():
      if pp[k]: V[j]=V.get(j,Z)+w*pp[k]
     yield [sum((v*xx[j] for j,v in V.items() if xx[j]),Z) for xx in dx]
 X=(F(19,100),F(233,1000))
 assert X[0]>shift
 def ipick(Y):
  a,b=X
  assert ctr(U,T,(a,a),Y,B)[1]<0<ctr(U,T,(b,b),Y,B)[0]
  l,u=a,b
  for _ in range(10):
   w=(l+u)/2
   if ctr(U,T,(w,w),Y,B)[1]<0:l=w
   else:u=w
  low=l
  l,u=a,b
  for _ in range(10):
   w=(l+u)/2
   if ctr(U,T,(w,w),Y,B)[0]>0:u=w
   else:l=w
  return low,u
 for label,A,D,xl,xh in tiles:
  X=(xl,xh);assert X[0]>shift
  Y=(A,D)
  if stage=='guards':
   for row in control_rows(U,X,Y):
    assert row[0].box(B)[1]<0<row[-1].box(B)[0]
    assert all((b-a).box(B)[0]>0 for a,b in zip(row,row[1:]))
   if D==1:
    assert X[0]<wa<wb<X[1]
    assert ctr(U,T,(wa,wa),(F(1),F(1)),B)[1]<0<ctr(U,T,(wb,wb),(F(1),F(1)),B)[0]
    print('PASS exact same-root onset bracket',j,wa,wb,flush=True)
   print('PASS broad U, U_w, G:',label,A,D,flush=True)
   continue
  L,H=ipick(Y)
  sa=Aff.unit('S',Y);shelf=[]
  for i in range(16):
   x=Aff.unit('W',(L+(H-L)*F(i,16),L+(H-L)*F(i+1,16)))-shift
   assert x.box()[0]>0
   xp=[Aff(1)];sp=[Aff(1)];tp=[Aff(1)]
   for _ in range(16):
    xp.append(xp[-1]*x);sp.append(sp[-1]*sa);tp.append(tp[-1]*t)
   def E(Q,n):
    assert all(j%2==0 and 0<=n-i-j<=16 for k,i,j in Q)
    return sum((v*tp[k]*xp[n-i-j]*sp[j//2] for (k,i,j),v in Q.items()),Aff())
   g=E(GA,7);f=E(PC,7)
   uv=(f+(Co['A7']+Co['ERR_7_0'])*g).box()
   if uv[0]>0 or uv[1]<0:continue
   dd,ll,mm,bb,cc=(g*E(Q0,n)-E(QA,n)*f for (QA,Q0),n in zip(forms,(6,5,3,4,5)))
   db=dd.box()
   assert db[1]<0
   lo,hi=times(ll.box(),inv(db))
   assert lo<=hi
   P=3*ll+2*t*sa*mm
   Q=-4*t*sa*bb
   R=2*t*sa*cc
   ctrs=(P+lo*Q+lo*lo*R,P+(lo+hi)/2*Q+lo*hi*R,P+hi*Q+hi*hi*R)
   shelf.append(max(w.box()[1] for w in ctrs))
  assert shelf
  m=max(shelf)
  print('fixed-count shifted upper',label,A,D,m,flush=True)
  assert m<0,'late-quarter control straddles'
  print('PASS exact fixed-count shifted sign:',label,A,D,'root tube',(L,H),flush=True)
 if stage=='cubic':print('PASS complete fixed positive integer count',j,'closed p=[0,1]',flush=True)

b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()},s)
