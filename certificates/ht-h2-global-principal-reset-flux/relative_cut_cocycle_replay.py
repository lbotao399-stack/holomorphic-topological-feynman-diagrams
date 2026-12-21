import sys
from fractions import Fraction as F
import sympy as S
g,w,x,y,z,m,L=S.symbols('g w x y z m L')
i=S.I;a=i+w;b=-a/(1+a);f=a*b-b
assert S.cancel(f-(-a+2-2/(1+a)))==0
assert S.cancel(f.subs(w,0)-1)==0 and S.cancel(S.diff(f,w).subs(w,0)-(-1-i))==0
Y0=m*(1-L*L);Y=Y0/(1+g*L)
assert S.cancel(S.diff(Y,g)+L*Y/(1+g*L))==0
d=-m*L;X=d*y;Z=x*z-m*y
Xp=m+d; Zp=m-d
assert S.cancel(a*b*Xp*y+a*Xp*Zp+b*y*Zp-(f*d*y+a*(Xp*Zp-m*y)))==0
# Exact changes in both reference star polynomials along the complex cut graph.
U=lambda yy:d*yy+i*(m*m-d*d-m*yy)
V=lambda yy:-d*(1-yy)+i*((1-m)*(yy-m)-d*d)
assert S.cancel(U(Y)-U(Y0)-(d-i*m)*(Y-Y0))==0
assert S.cancel(V(Y)-V(Y0)-(d+i*(1-m))*(Y-Y0))==0
K=F(1,50);H=F(1,100)
assert F(2)/(1-K)<3 and (3+K)/(1-K)<4
assert F(3,2)/(1-K)<2 and 4*(1+K/(1-K))<5
assert 3*K+5*H<F(1,4)
assert 3*F(1,200)/(1-F(1,200))<K
assert F(201,10000)/(2-F(201,10000))<K
assert S.simplify(S.exp(-2*S.pi*i*F(11,2))+1)==0
if len(sys.argv)>1:
 R={tuple(r[:-1]):r[-1] for r in (list(map(int,l.split())) for l in open(sys.argv[1]))}
 assert len(R)==718
 for (a,b,c,d,e,f,p,q,r,s),v in R.items():
  assert r==s==0 and R[d,e,f,a,b,c,q,p,s,r]==v
print("PASS: exact cut-graph transport identities, sheet flip, and joint holomorphic ratio disks")
