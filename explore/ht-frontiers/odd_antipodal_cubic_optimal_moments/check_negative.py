from fractions import Fraction as F
from math import isqrt
Q=1<<96
def i(x):return F(x),F(x)
def a(x,y):return x[0]+y[0],x[1]+y[1]
def s(t,x):
 t=F(t);return (t*x[0],t*x[1]) if t>=0 else (t*x[1],t*x[0])
def r(x):
 x=F(x); k=isqrt(x.numerator*Q*Q//x.denominator)
 return F(k,Q),F(k+1,Q)
def u(x):return r(1+x*x)
def sm(seq):
 q=i(0)
 for x in seq:q=a(q,x)
 return q
def law(m,n,l):
 b=(n-l*m)/(m-l);p=(m-l)/(b-l)
 return b,p
def mix(p,x,y):return a(s(1-p,x),s(p,y))
P=[F(123,20),F(191,150),F(77,60),F(97,75)]
N=[(F(1,5),F(3,2))]+[(F(47,35)+F(j,1000),F(1,2)) for j in range(-3,4)]
assert sum(P)/2==sum(x*w for x,w in N)==5
assert len(set(P))==4 and len(set(x for x,_ in N))==8
mu=sum(x*x for x in P)/10; nu=sum(x**3 for x in P)/10
assert (mu,nu)==(F(641453,150000),F(215054893,9000000))
L=min(P); bp,wp=law(mu,nu,L)
assert (bp,wp)==(F(276746473,45045300),F(22545322801,36564798500))
Pf=mix(wp,u(L),u(bp)); Pg=mix(wp,s(L,u(L)),s(bp,u(bp)))
nn=sum(w*x*x for x,w in N)/5
assert nn==F(22300049,17500000)
L=F(1,5); bn,wn=law(F(1),nn,L)
assert (bn,wn)==(F(18800049,14000000),F(11200000,16000049))
f=lambda w:a(i(w*w),s(2*w,u(w)))
g=lambda w:a(i(3*w**3),s(2*w*w,u(w)))
def BT(Nf,Ng):
 B=a(a(i(9+5*mu),s(-10,Pf)),s(5,Nf))
 T=a(a(s(10,Pg),i(-15*nu)),s(5,Ng))
 return B,T
def mul(x,y):
 v=[a*b for a in x for b in y];return min(v),max(v)
U=sm([s(F(1,2),u(x)) for x in P]+[s(w,u(x)) for x,w in N])
B,T=BT(a(f(F(1)),i(nn-1)),g(F(1)))
old=a(mul(B,U),T);assert -4<old[0] and old[1]<-3
B,T=BT(mix(wn,f(L),f(bn)),mix(wn,g(L),g(bn)))
new=a(s(10,B),T);assert B[0]>0 and 17<new[0] and new[1]<18
import sympy as Sy
w=Sy.Symbol("w",nonnegative=True);su=Sy.sqrt(1+w*w);rr=w/su
assert Sy.simplify(Sy.diff(w*w+2*w*su,w,3)-6/su**5)==0
assert Sy.simplify(Sy.diff(2*w*w*su+3*w**3,w,3)-(18+6*rr*(4-3*rr**2+rr**4)))==0
print('PASS negative Hermite derivative identities and directed N15 strict improvement')
