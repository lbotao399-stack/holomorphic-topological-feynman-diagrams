import pickle,sys,sympy as S
from math import factorial
from fractions import Fraction as F
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
AA=QQ.frac_field('a'); a=AA.gens[0]; RR,x,y,z=ring('x y z',AA); b=-a/(1+a)
R=pickle.load(open(sys.argv[1],'rb'))
U=a*b*x*y+a*x*z+b*y*z
V=-a-(a+a*b)*x-(b+a*b)*y-(a+b)*z
lead=RR.zero
for (I,J,K,L,M,N,p,q,r,s),c in R.items():
 E=2*(I+J+K+2*p+q)+min(2*(r+s),9)-27
 if E!=4:continue
 assert sorted([r,s])==[3,4]
 # shared gamma factor omitted, both ordered bins share it.
 lead+=c*(1+a)**(r-s)*a**(I+L)*b**(J+M)*x**I*y**J*z**K*U**p*V**q

assert not lead
u,e,X,t,v=S.symbols('u e X t v',real=True)
I=S.I; az=I+u; bz=-(1+e)*az/(1+az); T=-e*az
s0=1/(1+e);kap=(az-1)/(2*(1+az))
xx=X*(1-t)/2;yy=e*s0+X*v;zz=X*(1+t)/2
Uex=lambda A,B,C:az*bz*A*B+az*A*C+bz*B*C
qar=az*bz*(1-t)*v/2+az*(1-t*t)/4+bz*(1+t)*v/2
bb=-az*(S.Rational(1,2)-kap*t)
dd=az*((1+e)*v-S.Rational(1,2)-kap*t)
assert S.cancel(Uex(xx,yy,zz)-X*(e*bb+X*qar),extension=I)==0
assert S.cancel(Uex(1-xx,1-yy,1-zz)-X*(dd+X*qar),extension=I)==0
assert S.simplify(S.im(kap)-1/((1+u)**2+1))==0
jac=S.Matrix([az,bz]).jacobian([u,e]).det()
assert S.cancel(jac+az/(1+az),extension=I)==0
Wconst=az**3/(8*(1+az)**2*(-az)**S.Rational(9,2))
assert S.simplify(S.expand_complex(Wconst.subs(u,0))+S.sqrt(2)*(1+I)/32)==0
print("PASS: source E=2 vanishes identically over QQ(a), exact near-i edge geometry and actual two-form pullback")
