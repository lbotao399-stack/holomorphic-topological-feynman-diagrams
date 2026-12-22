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
 # Affine predictor w=x+t/4+1/120, with exact signs checked
 # in (t,u,p). Physical claims concern integer count 1 only.
 j=int(sys.argv[2]); assert 0<=j<16
 T=(F(1),F(1)); t=Aff(F(1))
 ps=tuple(F(k,64) for k in range(48,65))
 assert all(a<b for a,b in zip(ps,ps[1:]))
 P0=ps[j],ps[j+1]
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
 U=xf(P,7)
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
 # The same already verified physical tubes, with exact
 # overlapping closed seams from the j4 rescue through onset.
 last_j4=(F(47,4),F(29,2))
 H0=(F(23,2),F(53,4)); H1=(F(11),F(53,4)); H2=(F(21,2),F(53,4))
 assert ps[0]==F(3,4) and ps[4]==F(13,16) and ps[8]==F(7,8) and ps[-1]==1
 assert all(max(a[0],b[0])<min(a[1],b[1])
            for a,b in ((last_j4,H0),(H0,H1),(H1,H2)))
 H=H0 if j<4 else H1 if j<8 else H2
 axis=(F(22441,2048),F(94519,8192))
 assert H2[0]<axis[0]<axis[1]<H2[1]
 assert ps[0]*H0[1]<axis[0] and F(283,163840)<P0[0]*H[0]
 broad=(1/H[1]+F(31,120),1/H[0]+F(31,120))
 def isolate(Y):
  a,b=broad
  assert ctr(U,T,(a,a),Y,B)[1]<0<ctr(U,T,(b,b),Y,B)[0]
  left,right=a,b
  # Ten exact root-conditioned endpoint steps per side,
  # no assumption about numerical central root positions.
  for _ in range(10):
   z=(left+right)/2
   if ctr(U,T,(z,z),Y,B)[1]<0:left=z
   else:right=z
  lo=left;left,right=a,b
  for _ in range(10):
   z=(left+right)/2
   if ctr(U,T,(z,z),Y,B)[0]>0:right=z
   else:left=z
  hi=right
  assert lo<hi and ctr(U,T,(lo,lo),Y,B)[1]<0<ctr(U,T,(hi,hi),Y,B)[0]
  return lo,hi
 # One fixed algorithm, not a retry: non-improving endpoint
 # searches return that original strict endpoint. A later sign
 # failure is reported and never triggers a fallback rerun.
 X=isolate(P0)
 assert broad[0]<=X[0]<X[1]<=broad[1]
 assert X[0]-T[1]/4-F(1,120)>0
 regime="original strict tube" if X==broad else "nested strict tube"
 print("exact root tube",j,regime,tuple(map(str,X)),flush=True)
 for _ in [0]:
  if stage=='guards':
   for row in control_rows(U,broad,P0):
    assert row[0].box(B)[1]<0<row[-1].box(B)[0]
    # The exact U_u Bernstein coefficients are the successive
    # differences times the positive degree/width factor.
    assert all((b-a).box(B)[0]>0 for a,b in zip(row,row[1:]))
   if j==15:
    wa=1/axis[1]+F(31,120); wb=1/axis[0]+F(31,120)
    P1=F(1),F(1)
    assert broad[0]<wa<wb<broad[1]
    assert ctr(U,T,(wa,wa),P1,B)[1]<0<ctr(U,T,(wb,wb),P1,B)[0]
   print('exact combined endpoints, U_x, G guards passed',j,flush=True)
   continue
  out=[]
  for i in range(40):
   a,b=X; XX=a+(b-a)*F(i,40),a+(b-a)*F(i+1,40)
   u=Aff.unit('U',XX); x=u-t*F(1,4)-F(1,120); p=Aff.unit('P',P0)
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
   # C+1 = t p times this shifted signed ratio. Since t=1
   # and the entire p interval is strictly positive, signs agree.
   sh=3*l*d*d+2*t*pp[2]*(m*d*d-2*l1*l*d+d1*l*l)
   den=neg(d.box());assert den[0]>0
   out.append(times(P0,times(sh.box(),inv(poweri(den,3)))))
  assert out
  lower,upper=min(q[0] for q in out),max(q[1] for q in out)
  print(j,tuple(map(str,P0)),len(out),tuple(map(float,(lower,upper))),flush=True)
  assert lower<=upper and (upper<0 or lower>0)
  print("strict sign of C+1:", "negative" if upper<0 else "positive", flush=True)
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()},s)
