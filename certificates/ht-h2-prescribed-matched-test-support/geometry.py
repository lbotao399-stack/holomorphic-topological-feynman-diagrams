from fractions import Fraction as F
import sympy as S
import sys
u,e,x,y,s,w,xi,eta=S.symbols('u e x y s w xi eta',real=True)
i=S.I;a=u+i;c=1+a;q=1+u*u;T=-i*e*q
b=(T-a)/c;b0=-a/c;alpha=a/c
k=(1+u)**2+1; h=1+u+u*u
def sim(z):return S.cancel(z)
def st(x,y,z,b):return a*b*x*y+a*x*z+b*y*z
assert sim((alpha*(u*k)-a*h)+i*q)==0
A=s+u*k;B=s+h;C=s
assert sim(st(A,B,C,b0)-(-i*q*s+a*b0*u*k*h))==0
assert sim(st(s,s,s,b0))==0
w0=alpha*xi-a*eta;mu=alpha*xi+eta
assert sim(st(s+xi,s+eta,s,b)-(T*s*s+s*w0+T*s*mu+a*b*xi*eta))==0
assert sim(st(1-s-xi,1-s-eta,1-s,b)-(T*(1-s)**2-(1-s)*w0-T*(1-s)*mu+a*b*xi*eta))==0
d=lambda z,v:S.simplify(S.im(S.conjugate(z)*v))
assert sim(d(a,alpha-a)+q/k)==0
assert sim(d(-alpha,a)+q/k)==0
H=F(1,100)
assert (1+H)**2+1<3
assert 1-4*H>F(9,10)
assert 1+H+H*H<F(1011,1000)
assert 1-F(54,100)*F(1011,1000)>F(2,5)
assert F(23,50)*(1-H)>F(2,5)
if len(sys.argv)>1:
 R=[list(map(int,l.split())) for l in open(sys.argv[1])]
 assert sum(r[-1] for r in R)==15842
 for K,B0,B1,d0,d1,p0,p1,cnt in R:
  assert 0<=K<=7 and cnt>0 and min(B0,B1)>=18-K
  assert min(d0,d1)>=9 and min(p0,p1)>=5
  assert min(B0,B1)+min(F(K),F(9,2))-F(27,2)>=2
print("PASS: exact first-scale/normal branches, face determinants and uniform source exponents")
