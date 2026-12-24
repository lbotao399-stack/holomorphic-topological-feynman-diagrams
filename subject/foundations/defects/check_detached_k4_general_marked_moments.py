from fractions import Fraction as Q
import sympy as s
A,B,mu,X,D,L,M=s.symbols('A B mu X D L M')
V=mu+X
I=[Q(0),-Q(1,8),-Q(1,8)]
j=V*A*B*I[0]-(A+B)*V**2*I[1]+V**3*I[2]+D*L*M*V/2
j=s.expand((j+j.subs(X,-X))/2).subs(B,2*mu-A).expand()
assert s.simplify(j-mu*(mu**2-X**2+4*D*L*M)/8)==0
beta=[Q(1,2),Q(3,8),Q(5,16)] # B(n+3/2,1/2)/π
assert [(-1+2*b)/(n+1) for n,b in enumerate(beta)]==I
rho=s.symbols('rho',real=True)
u=lambda r:s.asin(r)+r*s.sqrt(1-r**2)
v=lambda r:s.sqrt(1-r**2)+r*s.asin(r)
assert s.simplify(s.diff(u(rho),rho)-2*s.sqrt(1-rho**2))==0
assert s.simplify(s.diff(v(rho),rho)-s.asin(rho))==0
print("Marked angular moments and cubic cancellation verified.")
