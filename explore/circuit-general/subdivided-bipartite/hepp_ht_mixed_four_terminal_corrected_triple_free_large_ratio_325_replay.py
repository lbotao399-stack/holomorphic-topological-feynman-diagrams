import sympy as s
from sympy.polys.rings import ring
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
def bcoef(cs,lo,hi):
 d=len(cs)-1
 loc=[sum(cs[i]*comb(i,a)*lo**(i-a)*(hi-lo)**a for i in range(a,d+1)) for a in range(d+1)]
 return [sum(loc[a]*R(comb(i,a),comb(d,a)) for a in range(i+1)) for i in range(d+1)]
def bound(A,z0,z1,k0,k1):
 ds=max(i for i,j in A);es=max(j for i,j in A)
 B=[bcoef([A.get((i,j),0) for j in range(es+1)],k0,k1) for i in range(ds+1)]
 C=[bcoef([B[i][j] for i in range(ds+1)],z0,z1) for j in range(es+1)]
 return min(v for c in C for v in c),max(v for c in C for v in c)


from math import lcm

U=[s.Poly(u.as_expr()*(1-(1+z)*k*x)**(2-[2,2,1,0][j]),x,z,k) for j,u in enumerate(U)]
for j,u in enumerate(U):
 raw=96*(1-z)*z**2*(1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**2
 direct=(1-k)**3*raw.subs(bs,1/z).subs(t,k/(1-k))
 assert s.cancel(direct-u.as_expr())==0

from functools import lru_cache
M,N=96,32
d=max(u.degree(z) for u in U)+M
e=max(u.degree(k) for u in U)+M
S=2**(4*M+2*max(u.degree(x) for u in U)+3*N+10)*factorial(N+4)
mom=[R(comb(2*n,n),4**n) for n in range(M+N+15)]
@lru_cache(None)
def coeff(i,j,n,h,mode):
 terms=[]
 for m in range(N+1):
  l=m+j
  C0=h**l
  C1=l*h**(l-1)
  C2=l*(l-1)*h**(l-2)
  pp=[C0,C1-C0,-C2+2*C1-C0][mode]
  terms.append(mom[i+n+m]*pp/((l+1)*factorial(m)))
 return (2*n+1)*mom[n]*sum(terms)
def block(h,mode):
 A=[[0]*(e+1) for _ in range(d+1)]
 for j,P in enumerate(U):
  for (i,g,l),v in P.terms():
   for n in range(M+1):
    c=S*v*coeff(i,j,n,h,mode)
    assert c.q==1
    c=int(c)
    for u in range(n+1):
     A[g+u][l+n]+=c*comb(n,u)
 return A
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
def sign_box(A,z0,z1,k0,k1):
 Z,F=transf(d,z0,z1);K,G=transf(e,k0,k1)
 B=[[sum(row[j]*ar[j] for j in range(e+1)) for row in K] for ar in A]
 C=[sum(row[i]*B[i][j] for i in range(d+1)) for row in Z for j in range(e+1)]
 return min(C),S*F*G


Q=R(17,26)
assert 15000*(300*Q**(M+1)*((2*M+3)/(1-Q)+2*Q/(1-Q)**2)+1000*R(3,2)**(N+4)*R((N+5)**2,factorial(N+1)))<R(1,10**6)
ranges=[(R(13,4),R('3.30'),R('.735')), (R('3.30'),R('3.40'),R('.722')), (R('3.40'),R('3.50'),R('.705')), (R(7,2),R(15,4),R('.672')), (R(15,4),R(4),R('.60'))]
# Define cut points in the compact reciprocal pin coordinate.
for h,mode in [(R(-3,2),1),(R(-1,2),0),(R(-1,2),2)]:
 A=block(h,mode)
 for b0,b1,t0 in ranges:
  kcut=t0/(1+t0)
  ks=(kcut,R(1,2)) if mode==1 else (R(0),kcut)
  l,dn=sign_box(A,1/b1,1/b0,*ks)
  print(h,mode,b0,b1,t0,float(R(l,dn)),flush=True)
  assert l*10**6>dn
