#!/usr/bin/env python3
"""Exact directed physical half-geodesic cap fixture; standalone stdlib."""
from fractions import Fraction as F
from math import isqrt, factorial
SCALE=10**51
P=9; N=2*P
def ceil(a,b): assert b>0;return -((-a)//b)
class I:
 def __init__(self,l,h):assert l<=h;self.l=l;self.h=h
 def __add__(a,b):
  b=Q(b);return I(a.l+b.l,a.h+b.h)
 __radd__=__add__
 def __neg__(a):return I(-a.h,-a.l)
 def __sub__(a,b):return a+-Q(b)
 def __rsub__(a,b):return Q(b)+-a
 def __mul__(a,b):
  b=Q(b);z=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h];return I(min(z)//SCALE,ceil(max(z),SCALE))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=Q(b);assert b.l>0
  return a*I(SCALE*SCALE//b.h,ceil(SCALE*SCALE,b.l))
 def __rtruediv__(a,b):return Q(b)/a
def Q(x):
 if isinstance(x,I):return x
 x=F(x);return I(x.numerator*SCALE//x.denominator,ceil(x.numerator*SCALE,x.denominator))
Z=Q(0);O=Q(1)
def rt(x):
 x=Q(x);assert x.l>=0
 a=isqrt(x.l*SCALE);b=isqrt(x.h*SCALE)
 return I(a,b+(b*b<x.h*SCALE))
def log2():
 a=F(0);q=F(1,3)
 for i in range(70):a+=q/(2*i+1);q/=9
 return I(Q(2*a).l,Q(2*(a+q/((2*70+1)*(1-F(1,9))))).h)
def atan(k,N=65):
 a=F(0);q=F(1,k)
 for i in range(N):a+=(-1)**i*q/(2*i+1);q/=k*k
 b=a+(-1)**N*q/(2*N+1);return I(Q(min(a,b)).l,Q(max(a,b)).h)
PI=16*atan(5)-4*atan(239);LOG2=log2()
def con(c):return [Q(c)]+[Z]*N
def add(a,b):return [x+y for x,y in zip(a,b)]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def sc(a,b):return [x*b for x in a]
def mul(a,b):return [sum((a[j]*b[k-j] for j in range(k+1)),Z) for k in range(N+1)]
def inv(a):
 u=[O/a[0]]
 for k in range(1,N+1):u.append(-sum((a[j]*u[k-j] for j in range(1,k+1)),Z)/a[0])
 return u
def sqrt(a):
 u=[rt(a[0])]
 for k in range(1,N+1):u.append((a[k]-sum((u[j]*u[k-j] for j in range(1,k)),Z))/(2*u[0]))
 return u
def log(a,constant):
 u=mul([a[i+1]*(i+1) for i in range(N)]+[Z],inv(a))
 return [Q(constant)]+[u[i-1]/i for i in range(1,N+1)]
def prod(*a):
 r=con(1)
 for u in a:r=mul(r,u)
 return r
def sin(d):return [Q(0 if n%2==0 else F((-1)**(n//2),factorial(n))*d**n) for n in range(N+1)]
def cos(d):return [Q(0 if n%2 else F((-1)**(n//2),factorial(n))*d**n) for n in range(N+1)]
def sinc(d):return [Q(0 if n%2 else F((-1)**(n//2),factorial(n+1))*d**n) for n in range(N+1)]
def hor(ctx,a):
 b=con(0)
 for s in reversed(a):b=add(con(s),mul(ctx,b))
 return b
def roots32():
 w=Z
 for _ in range(3):w=rt((O+w)/2)
 v=rt(O-w*w);u,t=O,Z
 for j in range(32):
  if j%8==0:u,t=((O,Z),(Z,O),(-O,Z),(Z,-O))[j//8]
  yield u,t
  u,t=u*w-t*v,t*w+u*v
def run():
 # Y=(0,0,1), X=(3/5,0,4/5). Both have strictly positive
 # heights; this is a conditional cap, not integrated over X and Y.
 si,co=sin(F(1)),cos(F(1))
 W=con(0)
 for coT,siT in roots32():
  px,py=sc(si,coT),sc(si,siT)
  de=add(sc(px,F(3,5)),sc(co,F(4,5)))
  dc=sub(sc(px,F(3,5)),sc(co,F(4,5)))
  lam=add(sqrt(sc(sub(con(1),de),F(1,2))),sqrt(sc(sub(con(1),dc),F(1,2))))
  Fxu=sc(inv(mul(lam,lam)),2)
  Rho=prod(co,co,co,inv(sqrt(add(con(1),px))),inv(prod(sub(con(1),px),sub(con(1),px),sub(con(1),py))))
  Rho=sc(Rho,1/(8*rt(2)))
  W=add(W,prod(Rho,Fxu))
 W=sc(W,F(1,32))
 for j in range(1,N+1,2):assert W[j].l<=0<=W[j].h
 W0=5/(32*rt(2));assert max(W[0].l,W0.l)<=min(W[0].h,W0.h)
 a=sc(sub(con(1),co),F(1,2));c=sc(add(con(1),co),F(1,2))
 a2=sc(mul(sinc(F(1,2)),sinc(F(1,2))),F(1,4))
 alpha=mul(a,inv(c)); U=add(con(1),alpha)
 tz=sc(mul(alpha,inv(mul(U,U))),4)
 acoef=F(1); k=6*LOG2-F(16,3); A=[]; C=[]
 for n in range(N+1):
  A.append(Q(acoef/F(n+1))); C.append(A[-1]*(k+F(1,n+1)))
  acoef*=F((4*n+5)*(4*n+7),16*(n+1)**2)
  k+=F(2,n+1)-F(4,4*n+5)-F(4,4*n+7)
 az=mul(tz,hor(tz,A)); cz=mul(tz,hor(tz,C))
 lu=inv(sqrt(U)); L=mul(lu,az)
 Ltil=prod(lu,sc(inv(mul(U,U)),4),hor(tz,A))
 H=mul(lu,add(sub(con(F(16,3)),cz),mul(az,sub(con(2*LOG2),sc(log(U,0),2)))))
 S=prod(W,inv(sqrt(c)),sc(add(H,mul(L,sub(log(a2,-2*LOG2),log(c,0)))),1/(2*PI)))
 J=prod(W,Ltil,a2,inv(prod(c,sqrt(c))),con(1/PI))
 AA=mul(S,sinc(F(1))); CC=mul(J,sinc(F(1)))
 d=F(1,128);r=F(1,64); logd=-7*LOG2
 val=Z
 for j in range(P+1):
  val+=AA[2*j]*F(d**(2*j+2),2*j+2)+CC[2*j]*F(d**(2*j+4),2*j+4)*(logd-F(1,2*j+4))
 val*=2*PI
 err=(16*(d/r)**(2*P+2)/(1-(d/r)**2))*(10*W0*d**2/(2*P+4)+24*W0*d**4*(5+F(1,2*P+6))/(2*P+6))
 app=I(val.l-err.h,val.h+err.h)
 def fmt(u,upper):
  D=10**22
  n=ceil(u*D,SCALE) if upper else (u*D)//SCALE
  return f'{n//D}.{n%D:022d}'
 print('X=(3/5,0,4/5), Y=(0,0,1); genuine original half yu; delta=1/128')
 print('directed quadrature-only',fmt(val.l,False),fmt(val.h,True))
 print('explicit Cauchy charge',fmt(err.h,True))
 print('certified conditional cap',fmt(app.l,False),fmt(app.h,True))
if __name__=='__main__':run()
