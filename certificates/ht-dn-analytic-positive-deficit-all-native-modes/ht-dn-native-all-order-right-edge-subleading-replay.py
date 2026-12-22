import sympy as s
from itertools import combinations
K,l,h,N,t,z,j=s.symbols('K l h N t z j')
xs=[K,l,h,N]; p=[t,-2*t,t,s.Integer(1)]; m=K+h+N; v=m+l; H=h+N; U=K+h
Q=(K**2+H**2+U**2+N**2-l**2)/2-m**2/4-v**2/2
L=U-m/4-s.Rational(7,2)*v
V3=-(K**3+H**3+U**3+N**3+l**3)/6+m**3/24+v**3/6
V2=-(K**2+H**2)/4-U**2/2+3*m**2/16+7*v**2/4
W=(K**4+H**4+U**4+N**4-l**4)/12-m**4/96-v**4/12
ev=lambda f:s.expand(f.subs(dict(zip(xs,p)),simultaneous=True))
g=[ev(s.diff(Q,x)) for x in xs]; HH=s.hessian(Q,xs); diag=[HH[i,i] for i in range(4)]
E=s.expand(z*ev(L)+z*z*ev(V3))
DG1=sum(p[i]*(z*diag[i]+z*z*g[i]**2)/2 for i in range(4))
DG2=0
for i in range(4):
 DG2+=p[i]*(z**3*g[i]**3+3*z*z*g[i]*diag[i])/6
 DG2+=p[i]**2*(z**4*g[i]**4+6*z**3*g[i]**2*diag[i]+3*z*z*diag[i]**2)/8
for i,k in combinations(range(4),2):
 DG2+=p[i]*p[k]*(z**4*g[i]**2*g[k]**2+z**3*(g[i]**2*diag[k]+g[k]**2*diag[i]+4*g[i]*g[k]*HH[i,k])+z*z*(diag[i]*diag[k]+2*HH[i,k]**2))/4
gradE=[ev(s.diff(z*L+z*z*V3,x)) for x in xs]
D1E=sum(p[i]*ev(s.diff(z*L+z*z*V3,x,2))/2 for i,x in enumerate(xs))
U1=s.integrate(s.expand(E+DG1),(t,0,1))
U0=s.integrate(s.expand(-6*z+z*z*ev(V2)+z**3*ev(W)+E**2/2+D1E+z*sum(p[i]*g[i]*gradE[i] for i in range(4))+E*DG1+DG2),(t,0,1))
def coeffrel(P):
 return s.expand(sum(c*4**(k-1)*s.prod(j-i for i in range(k-1)) for (k,),c in s.Poly(P,z).terms()))
ratio=s.factor((2*j+1)*coeffrel(U1)+coeffrel(U0))
print('Q',ev(Q),'L',ev(L),'V3',ev(V3),'V2',ev(V2),'W',ev(W))
print('g',g,'diag',diag,'Hess',HH)
print('U1',s.factor(U1),'U0',s.factor(U0),'B/A',ratio)
# moment n correction right edge: beta n^-a-1 correction -(a+1)(a+2)/2 for X^n.
# If rho=(1-X)^a (c+g'(1)(X-1)+...), then B/A=-(a+1)(a+2)/2-(a+1)g'(1)/c.
print('gprime/g',s.factor((-ratio-(j+3)*(j+4)/2)/(j+3)))
assert ev(Q)==s.Rational(1,4)
assert s.expand(U1+3*z/2)==0
assert s.expand(U0+z*(z*z-24*z+192)/32)==0
assert s.expand(ratio+(j*j-j+15)/2)==0
assert s.factor((-ratio-(j+3)*(j+4)/2)/(j+3)+(8*j-3)/(2*(j+3)))==0
