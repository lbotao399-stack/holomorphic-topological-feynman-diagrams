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










from fractions import Fraction as Q
from math import comb
qq,Ep=s.symbols('qq Ep')
qe=Q(162,215)
ratio=s.Rational(qe)
EtaPrime=(2*Ep-1-Ep**2/(1-qq))/(2*qq)
raw0=s.Poly(s.cancel((1+z)**5*U[0].as_expr().subs(k,qq/(1+z))),x)
mom=[Ep/(1-qq),(Ep/(1-qq)-1)/qq]
for j in range(raw0.degree()):
 mom.append(s.cancel(((1+j*(1+qq))*mom[-1]-s.Rational(2*j+1,2)*mom[-2])/(qq*s.Rational(2*j+1,2))))
F0=s.factor(s.cancel(sum(c*mom[i] for (i,),c in raw0.terms())))

m=s.symbols('m')

m,y=s.symbols('m y')
P=s.factor(s.cancel(F0.subs(Ep,1-qq*m)*3*qq/((1+z)**2*(1+z-qq)**2)))
def bez(expr,n):
 ex=s.Poly(expr,y)
 return [s.factor(sum(ex.nth(j)*s.binomial(k,j)/s.binomial(n,j) for j in range(k+1))) for k in range(n+1)]

def interval_poly(p,a,b):
 pol=s.Poly(p,qq);n=max(0,pol.degree())
 out=[]
 for i in range(n+1):
  out.append(sum(Q(c)*comb(k,j)*a**(k-j)*(b-a)**j*Q(comb(i,j),comb(n,j)) for (k,),c in pol.terms() for j in range(min(i,k)+1)))
 return min(out),max(out)
from math import comb
@lru_cache(None)
def means(q0):
 a=Q(1);K=M=Q(0)
 for j in range(320):
  K+=a;M+=a*Q(2*j+1,2*j+2);a*=q0*Q(2*j+1,2*j+2)**2
 tail=a/(1-q0)
 return M/(K+tail),(M+tail)/K
def monotone_p(poly,name,a,b,N,sg):
 for i in range(N):
  l,h=a+(b-a)*Q(i,N),a+(b-a)*Q(i+1,N)
  Ml,Mh=means(l)[0],means(h)[1]
  for w in (Ml,Mh):
   mn,mx=interval_poly(poly.subs(m,s.Rational(w)),l,h)
   assert (mn>0 if sg>0 else mx<0),(name,i,float(mn),float(mx))
 print(name,'exact strict q intervals',N,flush=True)

U=s.symbols('U')
P0=s.Poly(s.cancel(P.subs(m, s.Rational(1,2)+qq*U)/qq),z,qq,U)
print('P0',s.factor(P0.as_expr()),flush=True)
Dv=s.factor(s.cancel((2*(1-qq))*((1+z)*s.diff(P0.as_expr(),z)+qq*s.diff(P0.as_expr(),qq)) + (s.Rational(1,4)-4*U+3*qq*U+qq**2*U**2)*s.diff(P0.as_expr(),U)))
print('Dv degree',s.Poly(Dv,z,qq,U).degree_list(),flush=True)

from itertools import product
def bbern(expr,vs,lims):
 aux=s.symbols('a0:'+str(len(vs)))
 X=s.Poly(s.expand(expr.subs({v:s.Rational(lo)+s.Rational(hi-lo)*a for v,a,(lo,hi) in zip(vs,aux,lims)},simultaneous=True)),*aux)
 deg=tuple(max(0,d) for d in X.degree_list());A={i:Q(c) for i,c in X.terms()}
 for j,d in enumerate(deg):
  A={i:sum(A.get(i[:j]+(l,)+i[j+1:],0)*Q(comb(i[j],l),comb(d,l)) for l in range(i[j]+1)) for i in product(*[range(d0+1) for d0 in deg])}
 return min(A.values()),max(A.values())
def ub(q0,sg):
 if q0==0:return Q(1,16)
 return (means(q0)[sg]-Q(1,2))/q0
RR=Q(77,100);z0=Q(5,6)
bounds=[]
for j in range(16):
 a=RR*Q(j,16);b=RR*Q(j+1,16)
 lo,hi=bbern(Dv,(z,qq,U),((z0,Q(1)),(a,b),(ub(a,0),ub(b,1))))
 assert hi<0,(j,float(hi))
 bounds.append(hi)
print('strict fixed-t origin derivative sign over physical left ratio strip',float(max(bounds)),flush=True)
assert 2*Q(31,50)/(1+Q(31,50))<RR
C=(1-z)*(16*qq**2-12*qq*z**2-36*qq*z-24*qq+7*(z+1)**3)+m*(-24*qq**2*z**3-40*qq**2*z**2+16*qq**2*z+14*qq*z**4+46*qq*z**3+34*qq*z**2+2*qq*z-7*z**4-20*z**3-18*z**2-4*z+1)
fences=[(P, Q('.61838494'),Q('.61838496')), (C,Q('.78696262'),Q('.78696264'))]
for row,l,h in fences:
 for T,sg in [(l,-1),(h,1)]:
  q1=(1+z0)*T/(1+T)
  vals=[Q(row.subs({z:s.Rational(z0),qq:s.Rational(q1),m:s.Rational(w)})) for w in means(q1)]
  assert min(sg*v for v in vals)>0
  print('fixed 6/5 t fence',str(T),float(min(sg*v for v in vals)),flush=True)
print('complete exact targeted transition guards')

e1,e2=Q('.61838494'),Q('.61838496')
q1,q2=map(lambda t:(1+z0)*t/(1+t),(e1,e2))
# Dv is 2(1-q) times the fixed-time derivative with respect to z;
# subtract its explicit z contribution to isolate 2q(1-q)dP0/dq.
Dq=s.factor(Dv-2*(1-qq)*(1+z)*s.diff(P0.as_expr(),z))
c,d=bbern(Dq,(z,qq,U),((z0,z0),(q1,q2),(ub(q1,0),ub(q2,1))))
assert 0<c<=d
print('strict exact 2q(1-q) partial-time-origin response floor at 1e-12',int(c*10**12),flush=True)
print('PASS unique transverse fixed-b simple origin crossing in the directed time fence',flush=True)
