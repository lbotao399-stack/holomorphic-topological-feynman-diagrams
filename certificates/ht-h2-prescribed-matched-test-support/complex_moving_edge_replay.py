"""Exact geometry for the candidate analytically continued H2 path."""
import sympy as s
u,v,eps,A,B,C,x,y,z=s.symbols("u v eps A B C x y z",real=True)
I=s.I
w=u+I*v
a=I+w
q=1+w*w
T=-I*eps*q
b=(T-a)/(1+a)
alpha=a/(1+a)
S=(1+u)**2+(1+v)**2
xi=u*S/(1+v)
eta=1-v+u*(1+u)/(1+v)
f=lambda p:s.cancel(s.expand(p))
assert f(-I*q/a+1+I*w)==0
assert f(alpha*xi-a*eta+I*q)==0
V0=-I*q-alpha*(A-C)+a*(B-C)
rows=lambda p,js: s.Matrix([[s.diff(c,j) for j in js] for c in (s.re(p),s.im(p))])
signed=S/(a*s.conjugate(a)*(1+v))
assert f(rows(V0,(A,B)).det()*signed+1)==0
assert f(rows(V0,(B,C)).det()*signed+1)==0
U=a*b*x*y+a*x*z+b*y*z
V=U.subs({x:1-x,y:1-y,z:1-z}, simultaneous=True)
assert f(V.subs({x:0,z:0})-(T+(a-T)*y))==0
assert U.subs({x:0,z:0})==0
edge=eps*(1-v)/(1+eps*(1-v))
assert f(V.subs({x:0,z:0,y:edge,u:0}))==0
print("PASS: exact off-axis determinants and imaginary-axis finite-epsilon moving joint edge")
