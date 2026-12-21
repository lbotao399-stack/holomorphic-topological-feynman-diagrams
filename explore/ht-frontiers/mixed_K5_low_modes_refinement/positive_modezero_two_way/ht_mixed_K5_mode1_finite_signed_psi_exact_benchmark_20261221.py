#!/usr/bin/env python3
"""Physical mode-one benchmark with exact signed finite-psi support."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
P0=Path(__file__).resolve().parent/'ht_mixed_K5_mode0_archived_psi_second_geometry_20261221.py'
data=P0.read_bytes();assert sha256(data).hexdigest()=='fee6619b39d77639e58cbe33334684073abba0f8ff2be14b4d7be3bb68011b38'
src=data.decode().split('for sign in (1,-1):')[0]
exec(compile(src,str(P0),'exec'),globals())
def v_moment(k):
 return 2*(powI(vz,k+1)/(k+1)-2*powI(vz,k+3)/(k+3)+powI(vz,k+5)/(k+5))
W1=[v_moment(k) for k in range(2*M+N+1)]
zxy=4*Kxy/PI
for bank in (U,V):
 while len(bank)<=N+6:bank.append(B['mul'](bank[-1],bank[1]))
def mode1(sign):
 gx=qx**sign;gy=qy**sign
 X1=VV(gx,vx,cx);Y1=VV(gy,vy,cy)
 m=sc(mul(mul(t2,c2),mul(Y1,Y1)),gy*gy*cy*cy)
 coeff=[F(1,4)]
 for k in range(1,N+1):coeff.append(coeff[-1]*F(2*k-3,2*k)*F(2*k+1,2*k+4))
 J=A['series_apply'](m,coeff,at=0)
 D=A['inv'](add(sub(con(1),sc(tv,2)),t2))
 H=mul(mul(mul(D,mul(X1,X1)),mul(Y1,A['root'](Y1))),J)
 assert H[(0,0)]==F(1,4)
 e=(0 if sign>0 else 3)+2
 r=1/(2*max(F(1),gx,gy)); assert Tbar<r
 val=Z;err=F(0)
 for n in range(0,N+1,2):
  k=n+e+1;s=F(0)
  for (ni,l),a in H.items():
   if ni!=n:continue
   assert l%2==0
   s+=abs(a)*F(3,4)**l
   val+=(a/F(k))*sum(((U[k][j]-V[k][j])*W1[l+2*j] for j in range(M+1)),Z)
  err+=2*s*(bU**k+bV**k)*F(2,3)**(M+1)/(F(1,3)*k)
 err+=F(4,3)*313*Tbar**(e+1)*(Tbar/r)**(N+2)/((e+N+3)*(1-(Tbar/r)**2))
 E=Q(err)
 common=Q(cx)*rt(cx)/(2*PI*rt(2))
 if sign<0:common=common/(qx*qx*qy)
 return common*Kxy*zxy*(gx*gy*cx*cy)*I(val.l-E.h,val.h+E.h)
def j1bound(m,p):
 ml=max(0,m.l);mh=min(O.h,m.h);a=b=Z
 for i in range(p):
  x=F(i,p);y=F(i+1,p);u=Q(x);v=Q(y)
  fl=positive_sqrt((O-v*v)*(O-I(mh,mh)*v*v))
  fu=positive_sqrt((O-u*u)*(O-I(ml,ml)*u*u))
  mass=(y**3-x**3)/3
  a+=fl*mass;b+=fu*mass
 return (4/PI)*I(a.l,b.h)
# Reuse the independently geometrical theta,psi checker with exactly
# the insertion zxy*zxu*zyu and J1 rather than J0.
direct_src=src[src.index('def direct(sign,n):'):]
assert direct_src.count('Fx*Fy*jbound(ey*ey,24)')==1
assert direct_src.count('return A*Kxy')==1
direct_src=direct_src.replace('def direct(sign,n):','def direct1(sign,n):').replace('Fx*Fy*jbound(ey*ey,24)','Fx*Fy*ex*ey*j1bound(ey*ey,24)').replace('return A*Kxy','return A*Kxy*zxy')
exec(compile(direct_src,'independent Fermi order mode one','exec'),globals())
for sign in (1,-1):
 a=mode1(sign);d=direct1(sign,24)
 assert 0<d.l<a.l<a.h<d.h
 print('mode one signed longitudinal',sign,'analytic',pack(a),'direct Fermi',pack(d))
