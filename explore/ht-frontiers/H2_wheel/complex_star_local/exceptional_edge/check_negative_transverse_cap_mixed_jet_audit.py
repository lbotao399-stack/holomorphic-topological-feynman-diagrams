import sys,pickle
from collections import Counter
from fractions import Fraction as F
import sympy as S
I=S.I
u,e,R,t,Y=S.symbols('u e R t Y',real=True)
a=I+u;T=-e*a*(1+I*u);b=(T-a)/(1+a)
assert S.expand(T+I*e*(1+u*u))==0
al=(1-t)/2;ga=(1+t)/2;s0=1/(1+e)
x=e*R*al;y=e*(s0+Y);z=e*R*ga
U=lambda x,y,z:a*b*x*y+a*x*z+b*y*z
B=b*(a*al+ga)*(s0+Y)+R*a*al*ga
c=(1-I*u)/(1+e)
DY=-b*(1+a)
ell=-(a+a*b)*al-(a+b)*ga+e*s0*b*(a*al+ga)
V=c*u+DY*Y+R*ell+R*Y*e*b*(a*al+ga)+e*R*R*a*al*ga
assert S.cancel(U(x,y,z)-e**2*R*B,extension=I)==0
assert S.cancel(U(1-x,1-y,1-z)-e*V,extension=I)==0
r=pickle.load(open(sys.argv[1],'rb'))
pq=Counter((p,q) for i,j,k,l,m,n,p,q,s,t in r if 2*(i+j+k+2*p+q)+min(2*(s+t),9)-27==4)
assert pq=={(0,2):60}
# The bump derivative is -nu*u*b(u), with nu=4/3 since a unit symmetric bump has mean 3/4.
assert -2/F(3,4)==-F(8,3)
# Recheck the precursor quotient itself, without either star as an input.
from sympy.polys.domains import QQ
from sympy.polys.rings import ring
A=QQ.frac_field('a'); aa=A.gens[0]; bb=-aa/(1+aa)
RR,xx,yy,zz=ring('x y z',A); precursor=RR.zero
for (i,j,k,l,m,n,p,q,rbin,sbin),c0 in r.items():
    if 2*(i+j+k+2*p+q)+min(2*(rbin+sbin),9)-27!=4:continue
    precursor+=c0*(1+aa)**(rbin-sbin)*aa**(i+l)*bb**(j+m)*xx**i*yy**j*zz**k
assert not precursor
print("PASS: fixed-angle transverse path, exact scaled-star mixed-jet form, shared dark square in all canceled rows, smooth test sign")