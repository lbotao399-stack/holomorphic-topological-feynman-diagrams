
import sympy as s
from math import factorial as F,comb
K=s.symbols('K',nonzero=True,real=True);x,y=s.symbols('x y');i=s.I;t=s.symbols('t:3',real=True)
def Dder(labels,j,k):
 a,b=[l for l in range(3) if l!=j]
 return (-1)**k[j]*sum(s.Rational(comb(k[j],u)*F(k[a]+u)*F(k[b]+k[j]-u),1)/(labels[j]-labels[a])**(k[a]+u+1)/(labels[j]-labels[b])**(k[b]+k[j]-u+1) for u in range(k[j]+1))
def moment(p,labels):
 total=0
 for j in range(3):
  for d,c in s.Poly(s.expand(p.subs(t[j],t[j]+1)),*t).terms():
   degree=sum(d)+2
   c=s.re(c*i**(-degree))
   if c:total+=2*c*Dder(labels,j,d)/K**degree
 return s.factor(total)
eval0=lambda p:s.factor(p.subs({x:-i,y:0}))
a=s.Matrix([-2,-s.Rational(47,8)]);b=s.Matrix([1,-s.Rational(49,8)]);d=s.Matrix([s.Rational(864,145),-s.Rational(72,145)])
outs=[]
for vs,I,labels in [([a,b,-b],b,(-2,1,-1)),([b,a,-a],a,(1,-2,2))]:
 q=x*x+y*y; H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
 U=15*H/8+3*i*s.diff(H,x)/2+s.diff(H,y,2)/2
 D=5*H/4+i*s.diff(H,x)/2
 c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
 derv=lambda p,k:sum(comb(k,j)*c[0]**(k-j)*c[1]**j*eval0(s.diff(p,x,k-j,y,j)) for j in range(k+1))
 e=K*K*V/2
 P2=K*K*derv(H,2)/2-K*K*V*eval0(D)-K*derv(U,1)-e*(eval0(U)-K*derv(H,1))+e**2*eval0(H)/2
 outs.append(moment(P2,labels))
S2m2=8*d[0]*(a[0]+b[0])/27
assert outs==[-s.Rational(43314,145),s.Rational(46898,145)]
assert S2m2==-s.Rational(256,145)
assert s.factor(sum(outs)+S2m2)==s.Rational(3328,145)
print('generalized-source reflection-gap direct Watson receipts verified')

