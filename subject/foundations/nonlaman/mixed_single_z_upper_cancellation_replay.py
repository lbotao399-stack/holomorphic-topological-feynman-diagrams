import sympy as s
h,m,b=s.symbols('h m b')
L=h-m*m; L0=h-b
sig=-s.Rational(1,2)*(1/L+1/L0)
D=lambda r:s.cancel(s.diff(r,h)+sig*r)
r=L0/L
old=r+4*h*D(r)+s.Rational(4,3)*h*h*D(D(r))+h/(3*L0)
new=m*m*(L0*(5*h-L)/L**3-2*h/L**2-h/(3*L*L0))
assert s.cancel(old-new)==0
V=b-m*m;k=m*L0/L
assert s.cancel(s.diff(k,h)-m*V/L**2)==0
assert s.cancel(s.diff(k,h,2)+2*m*V/L**3)==0

k=s.symbols('k'); ps=[64*k*k-320*k+484,64*k*k-256*k+361,64*k*k-192*k+324]
ps=[s.Poly(p,k,domain=s.QQ).monic() for p in ps]
for i,p in enumerate(ps):
 assert p.gcd(p.diff()).degree()==0 and all(p.eval(j)!=0 for j in range(4))
 assert all(p.gcd(t).degree()==0 for t in ps[:i])
assert (64-54-3,70-54-3)==(7,13)
assert 6+13+1==20
print("exact M-pole cancellation, movable discriminants, and rank arithmetic passed")

