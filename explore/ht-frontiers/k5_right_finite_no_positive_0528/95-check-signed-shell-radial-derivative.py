from fractions import Fraction as F
from math import isqrt
D=1<<100
def cup(a,b): return -((-a)//b)
class I:
 def __init__(s,a,b=None):
  if isinstance(a,I):s.l,s.h=a.l,a.h;return
  aa,bb=F(a),F(a if b is None else b)
  s.l=aa.numerator*D//aa.denominator;s.h=cup(bb.numerator*D,bb.denominator)
 @staticmethod
 def raw(l,h):
  r=I(0);r.l,r.h=l,h;return r
 def __add__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);return I.raw(s.l+t.l,s.h+t.h)
 __radd__=__add__
 def __neg__(s):return I.raw(-s.h,-s.l)
 def __sub__(s,t):
  if isinstance(t,P):return NotImplemented
  return s+-I(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);a=[s.l*t.l,s.l*t.h,s.h*t.l,s.h*t.h];return I.raw(min(a)//D,cup(max(a),D))
 __rmul__=__mul__
 def rec(s):
  assert s.l*s.h>0
  return I.raw(D*D//s.h,cup(D*D,s.l))
 def __truediv__(s,t):return s*I(t).rec()
 def __rtruediv__(s,t):return t*s.rec()
 def root(s):
  assert s.l>0
  a=isqrt(s.l*D);b=isqrt(s.h*D)
  return I.raw(a,b+(b*b<s.h*D))
 def __repr__(s):return str((s.l/D,s.h/D))

class P:pass
class V:
 def __init__(s,a,b=0):
  if isinstance(a,V):s.a,s.b=a.a,a.b;return
  s.a,s.b=I(a),I(b)
 def __add__(s,t):t=V(t);return V(s.a+t.a,s.b+t.b)
 __radd__=__add__
 def __neg__(s):return V(-s.a,-s.b)
 def __sub__(s,t):return s+-V(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):t=V(t);return V(s.a*t.a,s.a*t.b+s.b*t.a)
 __rmul__=__mul__
 def root(s):
  a=s.a.root();return V(a,s.b/(2*a))
 def __truediv__(s,t):
  t=V(t);a=s.a/t.a;return V(a,(s.b-a*t.b)/t.a)
 def __rtruediv__(s,t):return V(t)/s
 def __pow__(s,n):
  t=V(1)
  for i in range(n):t=t*s
  return t
 def __repr__(s):return str((s.a,s.b))
assert F('.5315728301')+F('.001')<F('.535')
assert 4*F('.535')/(1-F('.535')**2)**2<5
assert (1+F('.5315728300')**2)/(1-F('.5315728300')**2)>F('1.78')
assert (1+F('.5315728301')**2)/(1-F('.5315728301')**2)+F('.005')<F('1.82')
assert F('1.78')-F('.005')>F('1.7')
assert F('1.78')**2-2*F('1.82')*F('.005')>F('1.7')
assert 1/F('1.7')**2<F('.35')
r=V(I('.53157283004977716','.53157283004977719'),1)
T=2*r/(1+r*r); C=(1+r*r)/(1-r*r)
R2=V(I(F(1,2)).root())
def beta(C):
 z=C-(C*C-1).root(); mm=z*z
 out=V(1);u=F(1);A=F(1);m0=V(1);n=26
 for i in range(1,n+1):
  u*=F(2*i-3,2*i);A*=F(2*i+1,2*i+4);m0=m0*mm
  out=out+m0*(u*A)
 E=F('.35')**(n+1)/(1-F('.35'))
 out=out+V(I(-E,E),I(-1000*E,1000*E))
 return out/z.root()/16
k=beta(C)/beta(C*C)*C.root()
F0=1/(1-r*r)+r*r/(1+r**4)
F1=r*R2*(1/(1-r*r)+(1+r*r)/(1+r**4))
F2=r*r/(1+r**4)
def cc(a):return (a+1/a)/2
def fn(c,s,ep):
 tri=[((c+s)*R2,(s-c)*R2),((c-s)*R2,(s+c)*R2)]
 if ep==0:
  Ds=[1-T*co for co,si in tri]
  Bs=[V(0)]+[T*si/d for (co,si),d in zip(tri,Ds)]
  Ws=[V(1)]+[k*d.root() for d in Ds]
  terms=[]
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3
   X=Bs[i]-(Bs[j]+Bs[l])/2;Y=Bs[j]-Bs[l]
   terms.append(X*X/2-5*Y*Y/8)
  P=((1+r*r)**2*Ds[0]*Ds[1])**2
  K=3*F0/8-F1*c/2+F2*(c*c-s*s)/8
 else:
  Bs=[T*si for co,si in tri]
  Ds=[1-u*u for u in Bs]
  z=[V(1)]+[(1+u).root()/d.root().root() for u,d in zip(Bs,Ds)]
  Ws=[V(1)]+[k*d.root().root() for d in Ds]
  terms=[]
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3
   zz=z[j]/z[l]
   terms.append(cc(z[i]**2/(z[j]*z[l]))*cc(zz**2)-cc(zz**3))
  P=(1+r*r)**4*Ds[0]*Ds[1]
  K=F0/8+F2*(c*c-s*s)/8
 return K*sum(w*q for w,q in zip(Ws,terms))/(P*P.root().root())
N=2048
Z=[V(0),V(0)]
for i in range(N):
 t=V(I(F(i,N),F(i+1,N)));d=1+t*t;c=(1-t*t)/d;s=2*t/d
 for X,Y in ((c,s),(-s,c),(-c,-s),(s,-c)):
  for j in (0,1):Z[j]=Z[j]+fn(X,Y,j)*2/d/N
print("normalized radial shell endpoints",Z)
g=Z[1].b/Z[1].a-Z[0].b/Z[0].a
print("log ratio derivative",g)

assert F('-5.068')<F(g.l,D)<F(g.h,D)<F('-2.108')
print("PASS exact signed shell-ratio radial shape derivative")
