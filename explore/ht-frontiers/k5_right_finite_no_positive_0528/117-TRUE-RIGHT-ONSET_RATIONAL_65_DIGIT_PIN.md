# 10^-65 pin of true right K5 onset for explicit nonlinear five-cap center

The finite inverse boxes in the same-apex note are narrower than the old printed ~17-digit radial localization. Do not initialize nonlinear iteration by a rounded 17-digit radius. The previously independently verified uniqueness, allowed maximizing chamber and strict angular curvature ≤−56 are unchanged. This supplement uses exact higher precision only on the endpoints of that same onset system (no rank or Fourier repetition).

Set
    rlo=.53157283004977717137427257523054599864000822075026638259852650097,
    rhi=rlo+10^-65.
At a fixed rational x0 close to the unique maximizing azimuth, in the existing chamber, a strict lower-end upper bound on the actual chamber max is U(rlo,x0)+|U_x(rlo,x0)|²/112 by curvature ≤−56. The exact directed upper is less than −5·10^-66. At rhi the direct witness U(rhi,x0) is >8·10^-67. By the existing unique radial onset all three true near-right scans lie at r* inside this bracket. The calculation of beta ratio uses 384-bit dyadic outward intervals throughout its recurrence, beta terms 1..128 and rigorous geometric negative-tail enclosure. No numerical root finding is part of the proof (a high-precision numerical scout only gave the rational witness).

Use r_c=(rlo+rhi)/2 as the explicit rational starting center for the nonlinear contraction. Its distance to actual r* is at most 5·10^-66, much less than the chosen real-r radius in either x chart. The wide-five rank and exact pin noise/type bounds were interval-uniform on the old wider bracket, so remain valid at this rational center; no rerun. Evaluating the nonlinear model itself to input error scales 10^-31 or smaller would require tighter numerical primitive evaluation than the old point-rank replay (higher theta/alpha nodes, working precision and beta tail); the theorem's iteration is with the exact model and does not claim the old coarse directed intervals have that evaluation accuracy.

Standalone Python 3 (author EXIT0, <1 s). The pre-existing chamber curvature/uniqueness is a mathematical dependency, not reproved in this scalar localization.
```python
from fractions import Fraction as Q
q=Q
class I:
 def __init__(self,a,b=None): self.l=q(a);self.h=q(a if b is None else b)
 def __add__(self,b):
  if not isinstance(b,I): b=I(b)
  return I(self.l+b.l,self.h+b.h)
 __radd__=__add__
 def __neg__(self): return I(-self.h,-self.l)
 def __sub__(self,b): return self+-b if isinstance(b,I) else self+(-q(b))
 def __rsub__(self,b): return -self+b
 def __mul__(self,b):
  if not isinstance(b,I): b=I(b)
  a=[self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h]
  return I(min(a),max(a))
 __rmul__=__mul__
 def __truediv__(self,b):
  if not isinstance(b,I): b=I(b)
  assert b.l>0
  return self*I(1/b.h,1/b.l)
 def __rtruediv__(self,a): return I(a)/self
 def __pow__(self,n):
  v=I(1)
  for _ in range(n): v=v*self
  return v
from math import isqrt
D=1<<384
def sqrt(a):
 assert a.l>0
 rt=lambda x:isqrt(x.numerator*D*D//x.denominator)
 return I(Q(rt(a.l),D),Q(rt(a.h)+1,D))
Q=q; TT=I('.8288','.829'); kk=I('.95155','.953'); KT=I(0,'.5')
def calc(x,T=TT,k=kk):
 S=sqrt(1+x*x); Sx=x/S; Sxx=1/S**3
 D=S-T
 N=x*S+T*x*x
 s=N/D
 Nx=S+x*Sx+2*T*x; Nxx=2*Sx+x*Sxx+2*T
 sx=(Nx-s*Sx)/D
 sxx=(Nxx-2*sx*Sx-s*Sxx)/D
 sT=(x*x+s)/D
 A=1+T*x/S; B=1-T/S
 f=sqrt(A); m=sqrt(B)
 Ax=T/S**3; Bx=T*x/S**3
 Axx=-3*T*x/S**5;Bxx=T*(1-2*x*x)/S**5
 fx=Ax/(2*f); mx=Bx/(2*m)
 fxx=Axx/(2*f)-Ax*Ax/(4*f**3)
 mxx=Bxx/(2*m)-Bx*Bx/(4*m**3)
 fT=x/(2*S*f);mT=-1/(2*S*m)
 qF=(1-s-s*s)/2;qM=(s*s-s-1)/2
 qAp=(3-2*s)/2;qFp=(-1-2*s)/2;qMp=(-1+2*s)/2
 P=qAp+k*(f*qFp+m*qMp)
 dx=sx*P+k*(fx*qF+mx*qM)
 dxx=sx*sx*(-1-k*f+k*m)+sxx*P+2*k*sx*(fx*qFp+mx*qMp)+k*(fxx*qF+mxx*qM)
 dT=sT*P+KT*(f*qF+m*qM)+k*(fT*qF+mT*qM)
 return s,dx,dxx,dT,(-1+3*s-s*s)/2+k*(f*qF+m*qM)

def Z(x):
 def l(v):return (v.numerator*D)//v.denominator
 def h(v):return -((-v.numerator*D)//v.denominator)
 return I(Q(l(x.l),D),Q(h(x.h),D))
def beta_ratio(r):
 C=(1+r*r)/(1-r*r); H=C*C
 er=(1+r)/(1-r)
 e=Z(I(H)-sqrt(I(H*H-1)))
 def j(m):
  m=Z(m);p=I(1);S=I(1);u=Q(1);M=Q(1)
  for n in range(1,129):
   u*=Q(2*n-3,2*n);M*=Q(2*n+1,2*n+4)
   p=Z(p*m);S=Z(S+u*M*p)
  return Z(I(S.l-m.h**129/(1-m.h),S.h))
 return Z(sqrt(Z(e*er))*j(I(1/er**2))/j(e*e))
def k_for(r):
 C=(1+r*r)/(1-r*r)
 return beta_ratio(r)*sqrt(I(C))

rlo=Q('.53157283004977717137427257523054599864000822075026638259852650097')
rhi=rlo+Q(1,10**65)
x0=Q('.0829683866793531694182430056568912708721407373363763303330100603269014144344')
for sign,r in ((-1,rlo),(1,rhi)):
 T=I(2*r/(1+r*r)); K=k_for(r)
 s,dx,dxx,dt,U=calc(I(x0),T,K)
 if sign<0:
  upper=U.h+max(abs(dx.l),abs(dx.h))**2/112
  assert upper<-Q('5e-66')
  print("super-resolved onset lower margin",float(upper))
 else:
  assert U.l>Q('8e-67')
  print("super-resolved onset upper margin",float(U.l))
print("r bracket width",rhi-rlo)

```
