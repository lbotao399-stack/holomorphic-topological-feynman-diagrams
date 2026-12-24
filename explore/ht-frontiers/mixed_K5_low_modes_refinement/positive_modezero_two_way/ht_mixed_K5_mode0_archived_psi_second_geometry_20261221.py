#!/usr/bin/env python3
"""Second physical retained pair: exact analytic ψ series vs independent Fermi Riemann cover."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from runpy import run_path
from math import factorial
P=Path(__file__).resolve().parent
def pin(n,h,runname='<run_path>'):
 p=P/n;assert sha256(p.read_bytes()).hexdigest()==h
 return run_path(str(p),run_name=runname)
A=pin('ht_mixed_K5_mode0_exact_longitudinal_tail_fixture_20261221.py','cb1584f2053bb60131202b7302634790d628fd8454ee1147cdb26f16a793d357')
B=pin('ht_mixed_K5_half_geodesic_cap_high_order_fixture_20261221.py','77237a7c0a88a67fa865d379ad0ac3fa14fd01bed18d6fe8fedd6404c12fc1ba')
Q,I,PI,rt,SCALE=B['Q'],B['I'],B['PI'],B['rt'],B['SCALE']
N=26;M=64
A['mul'].__globals__['p']=N;A['inv'].__globals__['p']=N
A['root'].__globals__['B']=[F(1)]
for n in range(1,N+1):A['root'].__globals__['B'].append(A['root'].__globals__['B'][-1]*F(3-2*n,2*n))
B['con'].__globals__['N']=M
mul,add,sub,con,sc=[A[k] for k in ('mul','add','subtract','con','sscale')]
t,t2,tv,c2=[A[k] for k in ('t','t2','tv','c2')]
Z=Q(0);O=Q(1)
def powI(x,n):
 y=O
 for _ in range(n):y*=x
 return y
def sphere(q,v,c):
 C=(q+1/q)/2
 return ((q-1/q)/(q+1/q),v/C,c/C)
def chop(x):return F(x.h,SCALE)
def fmt(n,up):
 D=10**22;r=-((-n*D)//SCALE) if up else n*D//SCALE
 return f'{r//D}.{r%D:022d}'
def pack(a):return (fmt(a.l,False),fmt(a.h,True))
qx,qy=F(9,8),F(7,8);vx,vy=F(3,5),F(-3,5);cx=cy=F(4,5)
X=sphere(qx,vx,cx);Y=sphere(qy,vy,cy)
R=lambda i:2*F(63,64)**i/(1+F(63,64)**(2*i))
idx=lambda x:next(i for i in range(352) if R(i+1)<=x[2]<=R(i))
print('radial bins',idx(X),idx(Y),'physical archive quarter-compatible')
assert idx(X)//16==idx(Y)//16==2
Hxy=(1-X[0]*Y[0]-X[1]*Y[1])/(X[2]*Y[2])
Kxy=PI/(4*(Q(Hxy)+rt(Q(Hxy*Hxy-1))))
# Series solver uses exact w=v² to avoid signed elliptic cancellation.
q0=O+rt(2); cs=rt((O+rt(F(1,2)))/2)
q1=(O+cs)/rt(O-cs*cs)
def powbank(q):
 z=B['con'](0);z[1]=O
 cc=B['sub'](B['con'](1),z)
 T=B['inv'](B['add'](B['sqrt'](B['add'](B['con'](1),B['sc'](cc,q*q))),
                       B['sc'](B['sqrt'](cc),q)))
 W=[B['con'](1)]
 for _ in range(N+4):W.append(B['mul'](W[-1],T))
 bound=O/(rt(O+q*q/4)+q/2)
 return W,chop(bound)
U,bU=powbank(q0);V,bV=powbank(q1)
vz=rt(F(1,2));w=[2*(powI(vz,k+1)/(k+1)-powI(vz,k+3)/(k+3)) for k in range(2*M+N+1)]
# actual theta slice fixed |theta|<=pi/4, psi in [3 pi/8, 7 pi/16]
Tbar=F(273,1000)
assert chop(O/(rt(O+q0*q0/2)+q0*rt(F(1,2)))) < Tbar
def VV(g,a,c):
 A0=add(add(con(1),sc(tv,-2*g*a)),sc(t2,g*g))
 rad=sub(mul(A0,A0),sc(mul(t2,c2),4*g*g*c*c))
 return A['inv'](sc(add(A0,A['root'](rad)),F(1,2)))
def analytic(sign):
 gx=qx**sign; gy=qy**sign
 X0=VV(gx,vx,cx);Y0=VV(gy,vy,cy)
 m=sc(mul(mul(t2,c2),mul(Y0,Y0)),gy*gy*cy*cy)
 Cb=[F(1)]
 for n in range(1,N+1):Cb.append(Cb[-1]*F(2*n-3,2*n)*F(2*n-1,2*n+2))
 J=A['series_apply'](m,Cb,at=0)
 DD=A['inv'](add(sub(con(1),sc(tv,2)),t2))
 H=mul(mul(mul(DD,X0),A['root'](Y0)),J)
 assert H[(1,1)]==2+2*gx*vx+gy*vy
 e=0 if sign>0 else 3
 kBound=2*max(F(1),gx,gy)
 r=1/kBound; assert Tbar<r
 val=Z; err=F(0)
 for n in range(0,N+1,2):
  q=n+e+1;s=F(0)
  for (i,k),b in H.items():
   if i!=n:continue
   assert k%2==0
   s+=abs(b)*F(3,4)**k
   val+=(b/F(q))*sum(((U[q][l]-V[q][l])*w[k+2*l] for l in range(M+1)),Z)
  err += 2*s*(bU**q+bV**q)*F(2,3)**(M+1)/((1-F(2,3))*q)
 err += F(4,3)*50*Tbar**(e+1)*(Tbar/r)**(N+2)/((e+N+3)*(1-(Tbar/r)**2))
 eps=Q(err)
 C=Q(cx)*rt(cx)/(2*PI*rt(2)) # cx=cy
 if sign<0:C=C/(qx*qx*qy)
 return C*Kxy*I(val.l-eps.h,val.h+eps.h)
# Independent direct geometric cover: no t series or angular polynomials.
def sincos(x,cos):
 ans=Z
 for k in range(15):
  n=2*k+(0 if cos else 1)
  ans+=(F((-1)**k,factorial(n)))*powI(x,n)
 e=2*F(3,2)**30/F(factorial(30))
 er=Q(e).h
 return I(ans.l-er,ans.h+er)
def positive_sqrt(x):return rt(I(max(0,x.l),x.h))
def hfactor(X,U):
 H=(O-X[0]*U[0]-X[1]*U[1])/(X[2]*U[2])
 H=I(max(O.l,H.l),H.h)
 return O/(H+positive_sqrt(H*H-O))
def pois(X,j):return X[2]/(2*(O+(X[0] if j==0 else -X[0])))
def pow8(x,k):
 y=rt(rt(rt(x)));return powI(y,k)
def jbound(m,p):
 ml=max(0,m.l);mh=min(O.h,m.h)
 d=Q(F(1,p));a=b=Z
 for i in range(p):
  u=Q(F(i,p));v=Q(F(i+1,p))
  fl=positive_sqrt((O-v*v)*(O-I(mh,mh)*v*v))
  fu=positive_sqrt((O-u*u)*(O-I(ml,ml)*u*u))
  a+=fl*d;b+=fu*d
 return (4/PI)*I(a.l,b.h)
def direct(sign,n):
 A=Z
 th=[PI*(F(j,2*n)-F(1,4)) for j in range(n+1)]
 ps=[PI*(F(3,8)+F(j,16*n)) for j in range(n+1)]
 def bound_sin(a,b):
  f=sincos(a,False);g=sincos(b,False);return I(f.l,g.h)
 def bound_cos(a,b):
  f=sincos(a,True);g=sincos(b,True)
  if a.l<=0<=b.h:return I(min(f.l,g.l),O.h)
  return I(min(f.l,g.l),max(f.h,g.h))
 cxy=(PI/(2*n))*(PI/(16*n))
 thv=[(bound_cos(th[k],th[k+1]),bound_sin(th[k],th[k+1])) for k in range(n)]
 psq=[bound_sin(ps[k],ps[k+1])/bound_cos(ps[k],ps[k+1]) for k in range(n)]
 for c,tan in thv:
  for vv in psq:
   sa=c*vv;ss=sign*sa;cs=rt(O+sa*sa)
   def monotanh(z):
    Z0=I(z,z);return Z0/rt(O+Z0*Z0)
   xcoord=I(monotanh(ss.l).l,monotanh(ss.h).h)
   U=xcoord,tan/cs,c/cs
   ep=cs+sa
   if sign<0:ep=O/ep
   P0=c/(2*ep);P3=c*ep/2
   ex=hfactor(X,U);ey=hfactor(Y,U)
   Fx=ex*pow8(pois(X,0)/P0,3)*pow8(P3/pois(X,3),5)
   Fy=rt(ey)*pow8(pois(Y,0)/P0,3)*pow8(P3/pois(Y,3),1)
   A+=cxy*rt(c)*(O+U[1])/(4*PI*rt(2))*Fx*Fy*jbound(ey*ey,24)
 return A*Kxy
for sign in (1,-1):
 a=analytic(sign);d=direct(sign,24)
 assert max(a.l,d.l)<=min(a.h,d.h)
 print('sign',sign,'certified series',pack(a),'independent geometric',pack(d))
