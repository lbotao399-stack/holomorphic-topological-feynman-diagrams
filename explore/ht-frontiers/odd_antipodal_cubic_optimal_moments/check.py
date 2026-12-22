from fractions import Fraction as F
from math import isqrt
Q=1<<96
def ix(a,b=None):return (F(a),F(a if b is None else b))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
 v=[x*y for x in a for y in b];return min(v),max(v)
def scale(x,a):return mul(ix(x),a)
def sub(a,b):return add(a,scale(-1,b))
def rt(x):
 x=F(x);l=isqrt(x.numerator*Q*Q//x.denominator)
 return F(l,Q),F(l+1,Q)
def u(x):return rt(1+x*x)
def sums(xs):
 r=ix(0)
 for x in xs:r=add(r,x)
 return r
P=[F(11,2),F(149,100),F(3,2),F(151,100)]
N=[(F(1),F(3,2))]+[(1+F(j,100),F(1,2)) for j in (-4,-3,-2,-1,1,3,6)]
assert sum(P)/2==sum(t*a for t,a in N)==5
m=F(5);A=F(7);p2=sum(t*t for t in P)/(2*m);p3=sum(t**3 for t in P)/(2*m)
var=sum(a*(t-1)**2 for t,a in N)
assert (p2,p3,var)==(F(185001,50000),F(1765009,100000),F(19,5000))
assert scale(p2,u(p2))[1]<p3
u0=u(F(1));up=u(max(P))
U=sums([scale(F(1,2),u(t)) for t in P]+[scale(a,u(t)) for t,a in N])
mag=ix(p3*p3*(p3/(p2*p2)-1)/4)
den=(up[0]**3,up[1]**3)
mag=mul(mag,(1/den[1],1/den[0]))
B_o=add(ix(A+2+var),scale(m,sums([ix(p2+1),scale(2,sub(u0,rt(1+p3))),mag])))
T_o=scale(m,add(scale(2,u0),ix(3-p3)))
old=add(mul(B_o,U),T_o)
assert -8<old[0] and old[1]<-7
b=p3/p2;rho=p2*p2/p3
Uplus=add(ix(1-rho),scale(rho,u(b)))
B_n=add(ix(A+2+var),scale(m,add(ix(p2+1),scale(2,sub(u0,Uplus)))))
T_n=scale(m,sums([scale(2,u0),ix(3-3*p3),scale(2*p2,u(b))]))
new=add(scale(10,B_n),T_n)
assert B_n[0]>0 and 10<new[0] and new[1]<11
print('PASS distinct finite N15 example: old lower enclosure (-8,-7), new lower enclosure (10,11)')
