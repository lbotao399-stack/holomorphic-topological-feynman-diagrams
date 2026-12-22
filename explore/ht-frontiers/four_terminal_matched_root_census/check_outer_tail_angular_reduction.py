import sys, json, hashlib
from pathlib import Path
import sympy as s
from math import factorial
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
x,z,k=s.symbols('x z k')
U=[sum(s.Rational(n,d)*x**i*z**j*k**l for ((i,j,l),n,d) in row) for row in json.loads(raw)]
q=(1+z)*k
p=x*(1-x)*(1-q*x)
diff=lambda R: p*s.diff(R,x)+s.diff(p,x)*R/2
c=U[0].subs(x,0)
P=s.cancel(sum((-1)**j*factorial(j)*U[j]/x**(j+1) for j in range(4)))
R=2*c/x
res=s.cancel(P/(1-q*x)-diff(R))
r=s.cancel((1-q*x)*res).subs(x,1/q)/s.cancel((1-q*x)*diff(1/(1-q*x))).subs(x,1/q)
R+=s.cancel(r)/(1-q*x)
res=s.cancel(P/(1-q*x)-diff(R))
poly=s.Poly(res,x)
for n in range(poly.degree(),1,-1):
    top=poly.nth(n)
    R+=s.cancel(top/(q*(s.Rational(n)-s.Rational(1,2))))*x**(n-2)
    res=s.cancel(P/(1-q*x)-diff(R))
    poly=s.Poly(res,x)
a=16*(z-1)*k*k+(24-12*z-12*z*z)*k+7*z*z-7
b=(24*z**3+40*z*z-16*z)*k*k+(-14*z**3-32*z*z-2*z)*k+7*z*z+6*z-1
assert s.cancel(res+(1-k)**2*(1+z)*(a+b*x))==0
h=(1+3*q)/2
a0=s.diff(U[0],x).subs(x,0)+h*c
a1=s.diff(U[1],x,2).subs(x,0)/2+2*h*c
assert s.factor(-a0+s.Rational(3,2)*a1+32*(1-k)**2*(1-2*k)*(1-z)*(1-q))==0
print('PASS exact pinned tail endpoint reduction and first Watson coefficient')
