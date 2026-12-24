import sympy as s
from sympy.polys.rings import ring
from functools import lru_cache
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]


from math import comb,factorial
z,k=s.symbols('z k')
R=s.Rational
U=[]; Nnorm=0
for j,vv in enumerate(Qs):
 u=s.factor((96*(1-z)*z**2*vv.as_expr()).subs(bs,1/z))
 a,d=s.fraction(u);p=[2,2,1,0][j]
 assert s.expand(d-(1+t)**p)==0
 Nnorm+=sum(map(abs,s.Poly(a,x,z,t).coeffs()))
 pol=s.Poly(a,t)
 assert pol.degree()<=3+p
 U.append(s.Poly(s.expand(sum(c*k**i*(1-k)**(3+p-i) for (i,),c in pol.terms())),x,z,k))
assert Nnorm<15000
from math import lcm

U=[s.Poly(u.as_expr()*(1-(1+z)*k*x)**(2-[2,2,1,0][j]),x,z,k) for j,u in enumerate(U)]
for j,u in enumerate(U):
 raw=96*(1-z)*z**2*(1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**2
 direct=(1-k)**3*raw.subs(bs,1/z).subs(t,k/(1-k))
 assert s.cancel(direct-u.as_expr())==0
@lru_cache(None)
def transf(d,lo,hi):
 den=lcm(int(lo.q),int(hi.q))
 a,b=int(lo*den),int((hi-lo)*den)
 H=lcm(*(comb(d,i) for i in range(d+1)))
 pa=[a**i for i in range(d+1)];pb=[b**i for i in range(d+1)];pd=[den**i for i in range(d+1)]
 tmp=[[comb(i,j)*pa[i-j]*pb[j]*(H//comb(d,j)) for j in range(i+1)] for i in range(d+1)]
 B=[]
 for r in range(d+1):
  B.append([sum(tmp[i][j]*comb(r,j) for j in range(min(i,r)+1))*pd[d-i] for i in range(d+1)])
 return B,den**d*H




# Independent t=0 simplification: q=0, so the x integrals contain no tilt.
# Keep u=300/b as the scaled reciprocal coordinate.
uu=s.symbols('u')
from math import factorial
from functools import lru_cache
def iv(c): return c if isinstance(c,tuple) else (F(c),F(c))
def add(a,b):
 a,b=iv(a),iv(b);return a[0]+b[0],a[1]+b[1]
def neg(a):
 a=iv(a);return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 rr=[u*v for u in iv(a) for v in iv(b)]
 return min(rr),max(rr)
def div(a,b):
 x,y=iv(b)
 assert x>0 or y<0
 return mul(a,(1/y,1/x))
def sumiv(aa):
 q=iv(0)
 for a in aa:q=add(q,a)
 return q
def mag(a):return max(map(abs,a))
def pw(a,n):
 v=iv(1)
 for _ in range(n):v=mul(v,a)
 return v
N=25
mom=[F(comb(2*j,j),4**j) for j in range(70)]
@lru_cache(None)
def polys(j,du,dk):
 h=U[j].as_expr()
 if dk:h=s.diff(h,k)+s.Rational(3,2)*(1+z)*x*h
 h=h.subs(k,0).subs(z,uu/300)
 if du:h=s.diff(h,uu)
 return [(i,j,F(c)) for (i,j),c in s.Poly(h,x,uu).terms()]
def boxeval(U0,X0,du=0,dk=0,dx=0):
 assert mag(X0)<F(1,4)
 tail=2*F(1,4)**(N+1)/factorial(N+1)
 @lru_cache(None)
 def piece(j,k0,d):
  ret=iv(0)
  for q0 in range(min(d,j)+1):
   om=d-q0; i0=k0+om
   # w^{j+om} component from the single uniform auxiliary moment.
   ee=sumiv(mul(F(mom[i0+n],factorial(n)*(n+j+om+1)),pw(X0,n)) for n in range(N+1))
   ee=add(ee,(-tail,tail))
   ret=add(ret,mul(F(comb(d,q0)*factorial(j),factorial(j-q0)),mul(pw(X0,j-q0),ee)))
  return ret
 return sumiv(mul(c,mul(pw(U0,i),piece(j,x0,dx))) for j in range(4) for x0,i,c in polys(j,du,dk))
center=tuple(map(F,('1.0390185204980982','-.21596354634826528')))
r=F(1,10**10)
box=tuple((a-r,a+r) for a in center)
def val(aa):return [boxeval(*aa,dx=int(i)) for i in range(2)]
def jac(aa):return [[boxeval(*aa,du=1,dx=i),boxeval(*aa,dx=i+1)] for i in range(2)]
cen=tuple(map(iv,center));f0=val(cen); J0=jac(cen);J=jac(box)
P=s.Matrix([[s.Rational(sum(v)/2) for v in row] for row in J0]).inv()
P=[[F(v) for v in rr] for rr in P.tolist()]
rad=[sum(mag(sub(int(i==j),sumiv(mul(P[i][k],J[k][j]) for k in range(2)))) for j in range(2)) for i in range(2)]
err=[mag(sumiv(mul(P[i][k],f0[k]) for k in range(2))) for i in range(2)]
assert all(e+r*a<r for e,a in zip(err,rad))
U0,X0=box; B=div(300,U0)
assert F("288.73402547")<B[0] and B[1]<F("288.73402555")
Ftt=boxeval(*box,dx=2);Fu=boxeval(*box,du=1);Fk=boxeval(*box,dk=1)
assert Ftt[1]<0 and Fu[0]>0 and Fk[1]<0
gamma=div(mul(F(1,300),mul(pw(U0,2),Fu)),neg(Fk))
print("contraction rad / relative residual",list(map(float,rad)),list(map(float,[e/r for e in err])),flush=True)
print("b_end exact enclosure",list(map(float,B)),"phase",list(map(float,X0)),flush=True)
print("curvature and t pin slope",list(map(float,Ftt)),list(map(float,Fk)),flush=True)
print("endpoint slope coefficient",list(map(float,gamma)),flush=True)

assert F('.00011615497')<gamma[0] and gamma[1]<F('.00011615499')
