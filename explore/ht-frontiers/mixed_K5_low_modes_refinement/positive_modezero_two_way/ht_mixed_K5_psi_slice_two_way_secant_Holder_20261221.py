#!/usr/bin/env python3
"""Exact dual interval fixture: true ψ slice and its exact Hölder envelope."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from time import monotonic
P0=Path(__file__).resolve().parent/'ht_mixed_K5_mode0_archived_psi_second_geometry_20261221.py'
raw=P0.read_bytes()
assert sha256(raw).hexdigest()=='fee6619b39d77639e58cbe33334684073abba0f8ff2be14b4d7be3bb68011b38'
src=raw.decode().split('for sign in (1,-1):')[0]
exec(compile(src,str(P0),'exec'),globals())
def icbrt(z):
 assert z>=0
 a=0;b=1<<((z.bit_length()+2)//3+1)
 while b-a>1:
  m=(a+b)//2
  if m**3<=z:a=m
  else:b=m
 return a
def cbrt(z):
 a=icbrt(z.l*SCALE**2);b=icbrt(z.h*SCALE**2)
 return I(a,b+(b**3<z.h*SCALE**2))
def betaser(k):
 out=[O]; cur=F(1)
 for n in range(1,M+1):
  cur*=-(k-(n-1))/n;out.append(Q(cur))
 return out
def tail_poly(H,e,beta,scale,coarseT,vmBound,thetaSign):
 ang=betaser(beta)
 Wparts=[B['mul'](U[k],ang) for k in range(N+5)],[B['mul'](V[k],ang) for k in range(N+5)]
 iW=[(thetaSign**k)*powI(vz,k+1)/(k+1) for k in range(2*M+N+1)]
 ans=Z;err=F(0)
 for n in range(0,N+1):
  k=n+e+1;s=F(0)
  for (ni,l),b in H.items():
   if ni!=n:continue
   s+=abs(b)*F(3,4)**l
   ans+=(b/F(k))*sum(((Wparts[0][k][j]-Wparts[1][k][j])*iW[l+2*j] for j in range(M+1)),Z)
  err+=6*s*(bU**k+bV**k)*F(2,3)**(M+1)/(F(1,3)*k)
 r=1/coarseT
 err+=vmBound*Tbar**(e+1)*(Tbar/r)**(N+1)/((e+N+2)*(1-(Tbar/r)))
 E=Q(err)
 return scale*I(ans.l-E.h,ans.h+E.h)
def ratio_box(sg,n=16):
 lo=10**100; hi=0
 def sn(a,b):return I(sincos(a,False).l,sincos(b,False).h)
 def cc(a,b):
  f,g=sincos(a,True),sincos(b,True)
  return I(min(f.l,g.l),O.h if a.l<=0<=b.h else max(f.h,g.h))
 def vfactor(T,C,W,g,v,c):
  A=O-2*g*T*W*v+T*T*(g*g)
  D=A*A-4*g*g*c*c*T*T*C*C
  assert D.l>0
  return 2/(A+rt(D))
 R0=pow8(Q(cx),9)/pow8(Q(cy),18)
 for i in range(n):
  a,b=PI*F(i,4*n),PI*F(i+1,4*n)
  C=cc(a,b);W=sn(a,b)*sg
  for j in range(n):
   a,b=PI*(F(3,8)+F(j,16*n)),PI*(F(3,8)+F(j+1,16*n))
   S=C*sn(a,b)/cc(a,b)
   T=O/(rt(O+S*S)+S)
   Vx=vfactor(T,C,W,qx,vx,cx); Vy=vfactor(T,C,W,qy,vy,cy)
   MM=(T*C*qy*cy*Vy)*(T*C*qy*cy*Vy)
   JJ=I((O-MM/4).l,O.h)
   ratio=Vx/Vy
   z=pow8(C,9)*R0*ratio*rt(ratio)/(JJ*JJ*JJ)
   lo=min(lo,z.l);hi=max(hi,z.h)
 assert 0<lo<hi
 return I(lo,hi)
def check(sign):
 gx=qx**sign;gy=qy**sign;e=0 if sign>0 else 3
 vx0=VV(gx,vx,cx);vy0=VV(gy,vy,cy)
 m=sc(mul(mul(t2,c2),mul(vy0,vy0)),gy*gy*cy*cy)
 cb=[F(1)]
 for n in range(1,N+1):cb.append(cb[-1]*F(2*n-3,2*n)*F(2*n-1,2*n+2))
 J=A['series_apply'](m,cb,at=0)
 DD=A['inv'](add(sub(con(1),sc(tv,2)),t2))
 Hx=mul(DD,mul(vx0,A['root'](vx0)))
 Hy=mul(mul(DD,mul(vy0,A['root'](vy0))),mul(J,mul(J,J)))
 Sx=Q(cx)*rt(rt(rt(cx)))/(2*PI*rt(2))
 Sy=Q(cy*cy)*rt(rt(cy))/(2*PI*rt(2))
 if sign<0:Sx=Sx/(qx**3);Sy=Sy/(qy**3)
 R=2*max(F(1),gx,gy)
 AX=[tail_poly(Hx,e,F(19,16),Sx,R,F(48),sg) for sg in (1,-1)]
 BY=[tail_poly(Hy,e,F(5,8),Sy,R,F(72),sg) for sg in (1,-1)]
 for z in AX+BY: assert z.l>0
 AT=sum(AX,Z);BT=sum(BY,Z)
 lower=upper=Z
 for k,ss in enumerate((1,-1)):
  r=ratio_box(ss)
  l=cbrt(I(r.l,r.l));u=cbrt(I(r.h,r.h))
  den=l*l+l*u+u*u
  m=(l+u)/den;n=l*l*u*u/den
  L=Kxy*(m*AX[k]+n*BY[k]); U0=Kxy*cbrt(AX[k])*cbrt(AX[k])*cbrt(BY[k])
  print('thetaSign',ss,'ratio',pack(r),'secant lower',fmt(L.l,False),'Holder upper',fmt(U0.h,True))
  lower+=L;upper+=U0
 true=analytic(sign)
 print('same-support secant/Holder',fmt(lower.l,False),fmt(upper.h,True),'independent true series',pack(true))
 assert 0<lower.l<=true.l<=true.h<=upper.h
check(1)
