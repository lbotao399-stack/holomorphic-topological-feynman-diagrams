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
lo=bez(P.subs(z,y),4)
hi=bez(P.subs(z,2*qq-1+2*(1-qq)*y),4)
# q<=1/2: normalize the zero at q=0 before testing, and use increasing h=(m-1/2)/q.
U=s.symbols('U')
def ur(q0,sg):
 if q0==0:return Q(1,16)
 return (means(q0)[sg]-Q(1,2))/q0
def mor0(poly,name,sg):
 t=s.cancel(poly.subs(m,s.S.Half+qq*U)/qq);assert t.is_polynomial(qq,U)
 for l,h in [(Q(0),Q(1,10)),(Q(1,10),Q(1,4)),(Q(1,4),Q(1,2))]:
  for c in [ur(l,0),ur(h,1)]:
   mn,mx=interval_poly(t.subs(U,s.Rational(c)),l,h)
   assert (mn>0 if sg>0 else mx<0),(name,l,h,float(mn),float(mx))
 print(name,'near-q=0 cancellation and exact strict sign',flush=True)
mor0(lo[0],'left origin sign',-1)
mor0(lo[2],'third Bernstein coefficient',1)
mor0(P.subs(z,s.Rational(7,10)),'positive interior witness for q≤.5',1)
monotone_p(P.subs(z,s.Rational(7,10)),'positive interior witness for .5≤q≤.7',Q(1,2),Q(7,10),8,1)
monotone_p(P.subs(z,qq),'positive diagonal witness for .7≤q≤.908',Q(7,10),Q(227,250),64,1)
A2=76*qq-43;B2=152*qq**2-93*qq-8;A3=35*qq-12;B3=58*qq**2+13*qq-24
assert interval_poly(A2-B2/2,Q(1,2),Q(1))[0]>0
assert interval_poly(A2*B3-B2*A3,Q(2,3),Q(1))[0]>0
assert B2.subs(qq,s.Rational(2,3))<0 and interval_poly(s.diff(B2,qq),Q(1,2),Q(1))[0]>0
assert interval_poly(B3,Q(2,3),Q(1))[0]>0
A1=56*qq**2-59*qq+12;B1=qq*(112*qq**2-132*qq+29)
assert interval_poly(B1,Q(9,10),Q(1))[0]>0
assert s.expand(A1-B1+4*(qq-1)*(4*qq-1)*(7*qq-3))==0
assert s.factor(hi[0]-16*qq**3*(1-qq)**2*((8*qq-1)*m-4))==0
print('all fixed-q origin Bernstein shape and interior witness checks',flush=True)
V=s.symbols('V')
P0=s.factor(s.diff(P.subs(m,s.S.Half+qq*V),qq).subs({qq:0,V:s.Rational(1,16)}));assert s.expand(P0+3*(z+1)*(225*z**3-93*z**2-61*z+1)/8)==0
pz=s.Poly(P0,z)
roots=pz.intervals(eps=s.Rational(1,10**7))
assert len([I for I,mul in roots if 0<I[0]<I[1]<1 and mul==1])==2
print('exact origin limiting intervals at q=0',roots,flush=True)
Fh=s.factor(s.cancel(P.subs(z,2*qq-1+2*(1-qq)*y)/(4*(1-qq)**2)))
sub={qq:1,y:s.Rational(1,4),m:1}
D1=s.diff(Fh,y).subs(sub);D2=s.diff(Fh,m).subs(sub);D3=s.diff(Fh,qq).subs(sub)
print('origin near q1 normalized polynomial',s.factor(Fh.subs(qq,1)),flush=True)
assert (D1,D2,D3)==(-48,-s.Rational(9,2),-s.Rational(99,4))
print('dy,dm,dq',D1,D2,D3,'slope (1-m)',s.factor(D2/D1),flush=True)
