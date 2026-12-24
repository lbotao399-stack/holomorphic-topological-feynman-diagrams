from fractions import Fraction as F
from math import comb
import sys
from sympy.polys.domains import QQ_I
D=QQ_I
n=7;h=F(1,200); q0=F(9506936726019,10**12);B0=F(4737161,448000)
def mul(a,b):return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(n)]
S=[F(1),F(5,3)]+[F(3,4)**(j-1) for j in range(2,n)];W=[F(comb(j+8,8)) for j in range(n)]
for i in range(8):W=mul(W,S)
def tail(t,k):
 m=(1+F(5,3)*t+F(3,4)*t*t/(1-F(3,4)*t))**8/(1-t)**9
 return m-sum(W[j]*t**j for j in range(k))
def G(t):
 r=t/h
 return (F(100582749236449,10**12)*t+F(1695772271728239,10**12)*t*t
  +F(60502888718,10**8)*tail(t,3)+F(933127526016359,10**8)*tail(t,6)
  +F(17254440419,10**12)*(r**3 if r<=1 else r**5))
v=F(1,10000)
left=F(55,10000);right=F(37,10000)
left_M=(q0+G(left+v))/(1-left*left-4*v)**11
right_M=(q0+G(right+v))/(1-right-2*right*right-4*v)**11
assert (1-9*v)*F(999,1000)*B0-left_M>F(93,1000)
assert (1-9*v)*F(997,1000)*B0-right_M>F(78,1000)
assert 2*((36-73*right-99*right**3)**2+145**2)/(F(22321)*(2+2*right+right*right))>F(997,1000)**2
# Uniform logarithmic derivative bound: |g|>148? Use simpler >143 and |g'|<80.
assert F(145)-F(74,100)-F(103,10000)-F(99,10**6)>143
assert 74+2*F(103,100)+F(297,10000)<80
assert F(5)/F(99,100)+F(3)/F(139,100)+F(80,143)<9
def stars(a,x,y,z):
 b=-a/(1+a)
 f=lambda x,y,z:a*b*x*y+a*x*z+b*y*z
 return f(x,y,z),f(1-x,1-y,1-z)
x,y,z=map(D,[F(1,5),F(300001,10**6),F(3,5)])
u=D(0,F(1,20000));a=D(0,1)+u;b=-a/(1+a)
U,V=stars(a,x,y,z);U0,V0=stars(D(0,1),x,y,z)
assert U0.x<0 and U0.y<0 and U.x<0 and U.y>0 and V0.x>0 and V.x>0
rows=[list(map(int,l.split())) for l in open(sys.argv[1])]
assert len(rows)==718
sh=[a*x,b*y,z,a*(1-x),b*(1-y),1-z,U,V]
N=D.zero
for *r,c in rows:
 t=D(c)
 for m,k in zip(sh,r[:8]):t*=m**k
 N+=t
assert N
print("PASS: explicit complex rectangle for both lifts and genuine single-star local branch flip")
def numer(a,x,y,z):
 b=-a/(1+a);U,V=stars(a,x,y,z)
 sh=(a*x,b*y,z,a*(1-x),b*(1-y),1-z,U,V)
 p=D.zero
 for *r,c in rows:
  t=D(c)
  for m,k in zip(sh,r[:8]): t*=m**k
  p+=t
 return p
a0=D(0,1);yx=D(F(3,10))
assert numer(a0,x,yx,z)==D(F(-175019049,15258789062500000000),F(-1562311881,30517578125000000000))
U_cut,V_cut=stars(a0,x,yx,z)
assert U_cut==D(-F(3,50)) and V_cut==D(F(7,50),-F(1,10))
A=-F(U_cut.x.numerator,U_cut.x.denominator)
der=D(A,A)
assert der.y==(D(0,1)*der).y
# The witness for a localized loop lies strictly off the reference principal cut.
assert numer(a0,x,y,z)
rho=(z*(y-x))/(x*(z-y))
X,Y,Z=1-x,1-y,1-z
sigma=Z*(Y-X)/(X*(Z-Y))
assert abs(rho.x-1)<F(1,20) and abs(sigma.x-1)>F(1,20)
assert not rho.y and not sigma.y
print("PASS: exact center cut flux witness and separated bright/dark loop zeros")
