
from fractions import Fraction as F
from math import comb
from functools import lru_cache
import sympy as s
R=lambda a:s.Rational(str(a))
Q,Y,Z,U,K,W,m=s.symbols('q y z u k w m')
A=(1-Z)*(16*Q**2-12*Q*Z**2-36*Q*Z-24*Q+7*(Z+1)**3)
B=-24*Q**2*Z**3-40*Q**2*Z**2+16*Q**2*Z+14*Q*Z**4+46*Q*Z**3+34*Q*Z**2+2*Q*Z-7*Z**4-20*Z**3-18*Z**2-4*Z+1
S=s.Poly(s.cancel((A+B*m).subs(Z,2*Q-1+2*(1-Q)*Y)/(4*(1-Q)**2)),Q,Y,m)
assert s.cancel((4*(1-Q)**2*S.as_expr()).subs(Y,(Z-(2*Q-1))/(2*(1-Q)))-(A+B*m))==0
scale=10**34
@lru_cache(None)
def m_endpoint(q):
 assert 0<=q<1
 if q==0:return F(1,2),F(1,2)
 n=0;l=h=scale;L0=H0=L1=H1=0
 while True:
  L0+=l;H0+=h
  L1+=l*(2*n+1)//(2*n+2)
  H1+=(h*(2*n+1)+2*n+1)//(2*n+2)
  if h*q/(1-q)<=F(scale,10**21):
   tail=h*q/(1-q)
   return F(L1)/(H0+tail),(H1+tail)/L0
  aa=(2*n+1)**2*q.numerator;bb=4*(n+1)**2*q.denominator
  l=l*aa//bb; h=(h*aa+bb-1)//bb
  n+=1
  assert n<40000
@lru_cache(None)
def matrix(d,l,h):
 return [[sum(F(comb(k,j)*comb(i,j),comb(d,j))*l**(k-j)*(h-l)**j for j in range(min(i,k)+1)) for k in range(d+1)] for i in range(d+1)]
def tensor(P,intervals,degree=None):
 deg=tuple(map(int,P.degree_list())) if degree is None else degree
 terms=[(tuple(map(int,j)),F(v)) for j,v in P.terms()]
 mats=[matrix(d,*J) for d,J in zip(deg,intervals)]
 if len(deg)!=2:raise ValueError
 return [sum(v*mats[0][i][a]*mats[1][j][b] for (a,b),v in terms) for i in range(deg[0]+1) for j in range(deg[1]+1)]
def bounds(coeffs):return min(coeffs),max(coeffs)
def tup(a,b):return F(str(a)),F(str(b))
def poly(a,p,q):return s.Poly(s.expand(a),p,q)
def quartic_bound(qr,yr):
 m1,m2=m_endpoint(qr[0])[0],m_endpoint(qr[1])[1]
 lo=min(min(tensor(poly(S.as_expr().subs(m,R(mval)),Q,Y),(qr,yr))) for mval in (m1,m2))
 return lo
def cert(qp,denp,nump,label,maxlevel=12):
 G=max(denp.degree(K),nump.degree(K)),max(denp.degree(U),nump.degree(U))
 cells=0; margins=[]
 def doit(kr,ur,depth):
  nonlocal cells
  bb=(kr,ur)
  qc=bounds(tensor(qp,bb))
  den=tensor(denp,bb,G);num=tensor(nump,bb,G)
  assert min(den)>0
  cL,cH=bounds([a/b for a,b in zip(num,den)])
  assert cL>0
  yy=1-1/(2*cL),1-1/(2*cH)
  ll=quartic_bound(qc,yy)
  if ll>0:
   cells+=1;margins.append(ll);return
  assert depth<maxlevel,(label,bb,float(ll),tuple(map(float,qc)),tuple(map(float,yy)))
  j=depth%3
  rr=ur if j==2 else kr
  l,h=rr;mid=(l+h)/2
  for part in [(l,mid),(mid,h)]:
   if j==2:doit(kr,part,depth+1)
   else:doit(part,ur,depth+1)
 doit(tup(-1,1),tup(-1,1),0)
 print(label,cells,float(min(margins)),flush=True)
rows=[
(0,.08,1.54,1.605),(.08,.16,1.50,1.56),(.16,.24,1.466,1.52),(.24,.32,1.432,1.485),(.32,.41,1.395,1.455),
(.4,.46,1.369,1.416),(.46,.52,1.343,1.392),(.52,.58,1.314,1.368),(.58,.61,1.306,1.33),(.61,.64,1.291,1.316),(.64,.67,1.277,1.301),(.67,.70,1.261,1.287),
(.7,.724,1.249,1.273),(.724,.748,1.236,1.259),(.748,.772,1.222,1.245),(.772,.796,1.208,1.232),
(.796,.820,1.193,1.216),(.820,.832,1.186,1.2),(.832,.844,1.177,1.192),(.844,.856,1.169,1.184),(.856,.862,1.165,1.174),(.862,.868,1.16,1.17),(.868,.874,1.155,1.166),(.874,.88,1.15,1.161),(.88,.886,1.145,1.157),(.886,.892,1.140,1.151)]

cut={(.796,.82):(1.196,-7.05),(.844,.856):(1.171,-7.43),(.88,.886):(1.147,-7.85),(.886,.892):(1.1425,-7.95)}
import sympy as s
from sympy.polys.rings import ring
from functools import lru_cache
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]


from math import comb,factorial
z,k=s.symbols('z k')
R=s.Rational
U=[]; Nnorm=0
for j,vv in enumerate(Qs):
 u=s.factor((96*(1-z)*z**2*vv.as_expr()).subs(bs,1/z))
 a,d=s.fraction(u);p=[2,2,1,0][j]
 assert s.expand(d-(1+t)**p)==0
 Nnorm+=sum(map(abs,s.Poly(a,x,z,t).coeffs()))
 pol=s.Poly(a,t)
 assert pol.degree()<=3+p
 U.append(s.Poly(s.expand(sum(c*k**i*(1-k)**(3+p-i) for (i,),c in pol.terms())),x,z,k))
assert Nnorm<15000
from math import lcm

U=[s.Poly(u.as_expr()*(1-(1+z)*k*x)**(2-[2,2,1,0][j]),x,z,k) for j,u in enumerate(U)]
for j,u in enumerate(U):
 raw=96*(1-z)*z**2*(1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**2
 direct=(1-k)**3*raw.subs(bs,1/z).subs(t,k/(1-k))
 assert s.cancel(direct-u.as_expr())==0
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








q0=s.Rational(162,215)

import numpy as np
from fractions import Fraction as F
from math import comb, factorial,lcm
Dq=s.symbols('Dq')
VV=[s.Poly(s.cancel((1+z)**5*u.as_expr().subs(k,Dq/(1+z))),x,z,Dq) for u in U]
common=s.factor(s.gcd_list([v.as_expr() for v in VV]))
print('common angular factor',common,flush=True)
C=(1+z)**2*(1+z-Dq)**2
V0=[s.Poly(s.cancel(v.as_expr()/C),x,z,Dq) for v in VV]
assert all(s.cancel(c.as_expr()*C-v.as_expr())==0 for c,v in zip(V0,VV))
print('degree of normalized source core', [v.degree_list() for v in V0],flush=True)


R=lambda a:s.Rational(str(a))
Q,Y,Z,U,K,W,m=s.symbols('q y z u k w m')
# Preserve raw source U list no longer needed; V0 is frozen above.
M,N=620,70
@lru_cache(None)
def central_moments(q,j):
 ac=F(comb(2*j,j),4**j)
 l=(ac*scale).__floor__();h=(ac*scale).__ceil__()
 L=H=0
 for n in range(M+1):
  L+=l;H+=h
  aa=(2*n+3)*(2*(n+j)+1)*q.numerator
  bb=(2*n+2)*(2*(n+j)+2)*q.denominator
  l=l*aa//bb;h=(h*aa+bb-1)//bb
 qt=(2*M+3)*q**(M+1)/(1-q)+2*q**(M+2)/(1-q)**2
 return F(L,scale),F(H,scale)+qt
def scalar(b,t0,xi):
 b,t0,xi=F(str(b)),F(str(t0)),F(str(xi));z0=1/b;q0=(1+z0)*t0/(1+t0)
 sup=F(0);err=F(0)
 for j,P in enumerate(V0):
  angular=s.Poly(P.as_expr().subs({z:s.Rational(z0),Dq:s.Rational(q0)}),x)
  X=abs(xi)
  for (i,),v in angular.terms():
   a=F(v)*xi**j
   err+=abs(a)*X**(N+1)/(factorial(N+1)*(1-X/(N+2))*(1-q0)**2)
   for k0 in range(N+1):
    u=a*xi**k0/(factorial(k0)*(k0+j+1))
    a0,a1=central_moments(q0,k0+i)
    sup+=u*(a1 if u>=0 else a0)
 return sup+err
for tl,th,bl,bh in rows:
 if (tl,th) in cut:
  b_cut,xi=cut[(tl,th)]
  assert bl<b_cut<bh
  neglect=scalar(b_cut,th,xi)
  assert neglect<0,((tl,th),float(neglect))
  print('t upper face negative witness at new b lower bound',th,b_cut,xi,float(neglect),flush=True)
  bl=b_cut
 kc=(R(tl)/(1+R(tl)))*(1-K)/2+(R(th)/(1+R(th)))*(1+K)/2
 zc=(1/R(bh))*(1-U)/2+(1/R(bl))*(1+U)/2
 qpoly=poly((1+zc)*kc,K,U);dn=poly(1-zc,K,U);nm=poly(1-2*kc+kc*(1-zc),K,U)
 cert(qpoly,dn,nm,(tl,th),maxlevel=14)
print('complete direct early old-arm positive finite part',flush=True)
