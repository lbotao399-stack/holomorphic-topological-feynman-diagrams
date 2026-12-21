import sympy as s
from functools import lru_cache
from fractions import Fraction as F
from math import comb,lcm
z,t=s.symbols('z t')
@lru_cache(None)
def transf(d,lo,hi):
 den=lcm(int(lo.q),int(hi.q))
 a,b=int(lo*den),int((hi-lo)*den)
 H=lcm(*(comb(d,i) for i in range(d+1)))
 pa=[a**i for i in range(d+1)];pb=[b**i for i in range(d+1)];pd=[den**i for i in range(d+1)]
 tmp=[[comb(i,j)*pa[i-j]*pb[j]*(H//comb(d,j)) for j in range(i+1)] for i in range(d+1)]
 B=[]
 for r in range(d+1):
  B.append([sum(tmp[i][j]*comb(r,j) for j in range(min(i,r)+1))*pd[d-i] for i in range(d+1)])
 return B,den**d*H





A=(1-z)*(t*t+10*t-7+z*(5*t*t-2*t-7))
B=-t*t-2*t-1+z*(-12*t*t+10*t+6)+z*z*(15*t*t-18*t+7)+z**3*(10*t*t-14*t)
q=F(5,8)
a=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)]
assert (sum(v*F(2*j+1,2*j+2) for j,v in enumerate(a))+q**50/(1-q))/sum(a)<F(13,20)
def pos(poly,zl,zh,tl,th):
 P=s.Poly(poly,z,t); dz,dt=P.degree_list();cs=P.terms();den=lcm(*(int(v.q) for k,v in cs))
 cc=[(i,j,int(v*den)) for (i,j),v in cs]
 X,dz0=transf(dz,s.Rational(zl),s.Rational(zh));Y,dt0=transf(dt,s.Rational(tl),s.Rational(th))
 return F(min(sum(c*rx[i]*ry[j] for i,j,c in cc) for rx in X for ry in Y),den*dz0*dt0)
loo=F(2,7);hii=F(100,153);tor=F(3,5)
P=[(loo,hii,F(0),tor,0)];mn=F(100);seen=0
while P:
 zl,zh,tl,th,d=P.pop()
 l=min(pos(-A-B*m,zl,zh,tl,th) for m in (s.Rational(1,2),s.Rational(13,20)))
 if l>0:mn=min(mn,l);seen+=1;continue
 assert d<10,(zl,zh,tl,th,l)
 if d%2==0:
  zm=(zl+zh)/2;P.extend([(zl,zm,tl,th,d+1),(zm,zh,tl,th,d+1)])
 else:
  tm=(tl+th)/2;P.extend([(zl,zh,tl,tm,d+1),(zl,zh,tm,th,d+1)])
print('C>0 chart',seen,mn,float(mn))

