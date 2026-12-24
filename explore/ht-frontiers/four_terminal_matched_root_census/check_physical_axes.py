import sympy as s,json,hashlib,sys
from pathlib import Path
x,z,k,d,u,E=s.symbols('x z k d u E')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
target=[
 -(2*E+1)*(6*E**2+6*E*u+3*E-u)/2,
 (28*E**3+48*E**2*u+28*E**2+24*E*u**2+28*E*u+7*E+4*u**2+2*u)/2,
 -(2*E+2*u+1)*(-2*E**2+4*E*u-E+2*u**2+u)/2,
 -E*(2*E+2*u+1)**2/2
]

r,m0,m1=s.symbols('r m0 m1');a=E+s.Rational(1,2)
P1=[]
for j,L in enumerate(json.loads(raw)):
 U=sum(s.Rational(n,den)*x**i*z**v*k**l for ((i,v,l),n,den) in L)
 P=s.Poly(U.subs({x:1-u*d,z:1-d,k:(1-E*d)/2}),d)
 P1.append(P.nth(j+4))
R=(m0-2*r*m1)/3
Z=[(m0-R)/a]
m=[m0,m1]
for n in range(1,7):
 Z.append(s.expand(m[n-1]-a*Z[n-1]))
 if n>1:m.append(s.expand(((n-s.Rational(1,2))*m[n-1]-s.Rational(3,2)*Z[n])/r))
V=s.Poly(sum(r**j*(P1[j]+(3*u/2+3*a/2-j/r)*target[j]) for j in range(4)),u)
W=s.Poly(s.Rational(3,2)*(E/2-a*a)*sum(r**j*target[j] for j in range(4)),u)
C=s.expand(sum(c*m[j] for (j,),c in V.terms())+sum(c*Z[j] for (j,),c in W.terms()))

A=(4*E**2+2*E)*r**3-4*E**2*r**2+(1-10*E-28*E**2)*r+12*E**2-6*E
B=2*E*r**3-2*E*r**2+(1-12*E)*r+6*E-1
h=-A/(2*B)
num=s.factor(C.subs({m0:1,m1:h}))
der=s.factor(s.diff(A,r)+2*s.diff(B,r)*h+2*B*(h*h-m[2].subs({m0:1,m1:h})))
off=s.factor(2*num/(a*der))
target_off=-(13*r**5-82*r**4-121*r**3+1122*r**2+5256*r+3888)/(24*(r**4-10*r**3+23*r**2+96*r+72))
assert s.factor(off.subs(E,s.Rational(1,6))-target_off)==0

assert s.factor(off.subs(E,0)+(r+1)/2)==0
for j,T in enumerate(json.loads(raw)):
 U=sum(s.Rational(n,den)*x**i*z**l*k**m for ((i,l,m),n,den) in T)
 want=24*x*x*(k-1)**2*(2*k-1)**2*(2*k*x-1) if j==0 else 0
 assert s.factor(U.subs(z,1)-want)==0
print('PASS b=1 axis jets and t=1 axis old-root shift')
