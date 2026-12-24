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

M,N=20,32
d=max(u.degree(z) for u in U)+M
e=max(u.degree(k) for u in U)+M
A=[[0]*(e+1) for _ in range(d+1)]
S=2**(4*M+2*max(u.degree(x) for u in U)+2*N+2)*factorial(N+4)
mom=[R(comb(2*n,n),4**n) for n in range(M+N+15)]
h=R(-1)
for j,P in enumerate(U):
 for (i,g,l),v in P.terms():
  for n in range(M+1):
   c=S*v*mom[n]*sum(mom[i+n+m]*((m+j)*h**(m+j-1)-h**(m+j))/((m+j+1)*factorial(m)) for m in range(N+1))
   assert c.q==1
   c=int(c)
   for u in range(n+1):
    A[g+u][l+n]+=c*comb(n,u)
def transf(d,lo,hi):
 den=lcm(int(lo.q),int(hi.q))
 a,b=int(lo*den),int((hi-lo)*den)
 H=lcm(*(comb(d,i) for i in range(d+1)))
 B=[]
 for r in range(d+1):
  B.append([sum(comb(i,j)*a**(i-j)*b**j*(H//comb(d,j))*comb(r,j) for j in range(min(i,r)+1))*den**(d-i) for i in range(d+1)])
 return B,den**d*H
def sign_box(z0,z1,k0,k1):
 Z,F=transf(d,z0,z1);K,G=transf(e,k0,k1)
 B=[[sum(row[j]*ar[j] for j in range(e+1)) for row in K] for ar in A]
 C=[sum(row[i]*B[i][j] for i in range(d+1)) for row in Z for j in range(e+1)]
 return min(C),S*F*G

assert (1+R(82,125))*R(3,23)<R('.22')
# Absolute value of normalized weight sum is <15000. At xi=-1,
# absolute derivative and value combined cost at most four.
assert 15000*(8*R('.22')**(M+1)/(1-R('.22'))+10*R(N+5,factorial(N+1)))<R(1,10**6)
for z0,z1,k0,k1 in [(0,R(1,4),0,R(3,23)),(R(5,8),R(82,125),0,R(3,23)),(0,R(82,125),R(9,109),R(3,23))]:
 l,dn=sign_box(R(z0),R(z1),R(k0),R(k1))
 print(float(R(l,dn)),flush=True)
 assert l*10**6>dn
