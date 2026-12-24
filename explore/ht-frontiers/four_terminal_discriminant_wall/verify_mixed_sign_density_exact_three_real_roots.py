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
from math import comb,factorial
bp,tp=Q(5,4),Q(18,25);zz=1/bp;kk=tp/(1+tp);qq=(1+zz)*kk
N=115
polys=[[(e[0],Q(v)) for e,v in s.Poly(u.as_expr().subs({z:s.Rational(zz),k:s.Rational(kk)}),x).terms()] for u in U]
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mult(a,b):return a[0]*b,a[1]*b
M=[(Q(0),1/(1-qq)),(-1/qq,1/(qq*(1-qq)))]
for j in range(N+12):
 n=add(mult(M[-1],1+j*(1+qq)),mult(M[-2],-Q(2*j+1,2)))
 M.append(mult(n,1/(qq*Q(2*j+1,2))))
Fs=[]
for n in range(N+1):
 a=(Q(0),Q(0))
 for j in range(min(3,n)+1):
  f=factorial(n)//factorial(n-j)
  for k,u in polys[j]:a=add(a,mult(M[n-j+k],f*u))
 Fs.append(mult(a,Q(1,n+1)))
# normalized K positive; bound E/K by q and the tilted mean using exact series.
u=Q(1);d=m=Q(0)
for j in range(1200):
 d+=u;m+=u*Q(2*j+1,2*j+2);u*=qq*Q(2*j+1,2*j+2)**2
T=u/(1-qq)
Elo,Ehi=1-qq*(m+T)/d,1-qq*m/(d+T)
def bound(q):
 a,b=q;vals=[a+b*Elo,a+b*Ehi];return min(vals),max(vals)
def sg(q):
 lo,hi=bound(q);return '+' if lo>0 else '-' if hi<0 else '0' if lo==hi==0 else '?'
Gs=[]
for n in range(N+1):
 co=(Q(0),Q(0))
 for j in range(n+1):co=add(co,mult(Fs[j],(-1)**j*comb(n,j)))
 Gs.append(co)

# Recover exact rational raw pushforward A,B using the same jet and finite-pole data.
x,t=s.symbols('x t')  # V above is already the factored corrected jet table.
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(P,x)/(2*P))
A=s.factor(sum((-1)**j*s.factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
print("prek",flush=True)
D=s.factor(d(B)-A)
num,den=s.fraction(D)
print("den",den,flush=True)
Z=s.Poly(num,x,t)
print("degrees",Z.degree(x),Z.degree(t),flush=True)


assert s.factor(den-96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2)==0
from fractions import Fraction as F
from math import comb
from itertools import product
u,v,w=s.symbols("u v w")
def bernbox(blo,bhi,tlo,thi,dforce=None):
 poly=s.Poly(Z.as_expr().subs({x:u,t:s.Rational(tlo)+s.Rational(thi-tlo)*v,bs:s.Rational(blo)+s.Rational(bhi-blo)*w}),u,v,w)
 deg=poly.degree_list()
 a={i:F(z) for i,z in poly.terms()}
 for k,d in enumerate(deg):
  new={}
  for i in product(*[range(g+1) for g in deg]):
   new[i]=sum(a.get(i[:k]+(j,)+i[k+1:],0)*F(comb(i[k],j),comb(d,j)) for j in range(i[k]+1))
  a=new
 return a,deg
def split(a,deg,axis):
 l,r={},{};d=deg[axis]
 for ints in product(*[(range(g+1) if k!=axis else [0]) for k,g in enumerate(deg)]):
  ix=lambda j:ints[:axis]+(j,)+ints[axis+1:]
  L=[a[ix(j)] for j in range(d+1)]
  l[ix(0)]=L[0];r[ix(d)]=L[-1]
  for k in range(1,d+1):
   L=[(uu+vv)/2 for uu,vv in zip(L,L[1:])]
   l[ix(k)]=L[0];r[ix(d-k)]=L[-1]
 return l,r
def cert(blo,bhi,tlo,thi,dep=12):
 a,g=bernbox(blo,bhi,tlo,thi);S=[(a,0)];nd=0;bound=0
 while S:
  a,k=S.pop()
  if min(a.values())>=0:nd+=1;bound=max(k,bound);continue
  if k==dep:return False,k,nd
  ls=split(a,g,k%3);S.extend((x,k+1) for x in ls)
 return True,bound,nd

def polybox(expr,xlo,xhi,blo,bhi,tlo,thi,dforce=None):
 poly=s.Poly(expr.subs({x:s.Rational(xlo)+s.Rational(xhi-xlo)*u,t:s.Rational(tlo)+s.Rational(thi-tlo)*v,bs:s.Rational(blo)+s.Rational(bhi-blo)*w}),u,v,w)
 deg=dforce or tuple(max(k,0) for k in poly.degree_list())
 a={i:F(z) for i,z in poly.terms()}
 for k,d in enumerate(deg):
  a={i:sum(a.get(i[:k]+(j,)+i[k+1:],0)*F(comb(i[k],j),comb(d,j)) for j in range(i[k]+1)) for i in product(*[range(g+1) for g in deg])}
 return a,deg
def xranges(expr,lo,hi,dep):
 a,g=polybox(expr,lo,hi,BL,BH,TL,TH)
 S=[a]
 for _ in range(dep):S=[v for a in S for v in split(a,g,0)]
 return [(lo+(hi-lo)*F(k,len(S)),lo+(hi-lo)*F(k+1,len(S)),min(a.values()),max(a.values())) for k,a in enumerate(S)]
def ratrange(N,D,lo,hi,dep):
 # A common Bernstein degree yields a convex average of coefficient ratios.
 N=s.Poly(N,x,t,bs).as_expr(); D=s.Poly(D,x,t,bs).as_expr()
 da=[max(i,j) for i,j in zip(s.Poly(N,x,t,bs).degree_list(),s.Poly(D,x,t,bs).degree_list())]
 a,g=polybox(N,lo,hi,BL,BH,TL,TH,da); b,_=polybox(D,lo,hi,BL,BH,TL,TH,da)
 S=[(a,b)]
 for _ in range(dep):S=[(m,n) for a,b in S for m,n in zip(split(a,g,0),split(b,g,0))]
 for k,(a,b) in enumerate(S):
  assert min(b.values())>0
  values=[a[i]/b[i] for i in a]
  yield lo+(hi-lo)*F(k,len(S)),lo+(hi-lo)*F(k+1,len(S)),min(values),max(values)
from math import isqrt
DEN=10**15
def sq(x):
 m=isqrt(x.numerator*DEN**2//x.denominator)
 return F(m,DEN),F(m+1,DEN)
def out(x):return (F(x*DEN//1,DEN),F(-(-x*DEN//1),DEN))


BL=BH=bp;TL=TH=tp
# Bound full mass of normalized signed curvature density g=(1-u)^2 (kappa/pi) rho.
def abs_rat_bound(expr):
 N0,D0=s.fraction(s.factor(s.cancel(expr)))
 if D0.subs({bs:s.Rational(bp),t:s.Rational(tp),x:s.Rational(1,2)})<0:N0,D0=-N0,-D0
 vals=list(ratrange(N0,D0,F(0),F(1),4))
 return max(max(abs(l),abs(h)) for _,_,l,h in vals)
MA=abs_rat_bound(x*A);MB=abs_rat_bound((1-x)**2*B)
Mtot=96*(1-zz)*zz**2/(1+tp)**3*(MA+MB)
print('exact majorant for signed curvature total variation',float(Mtot),flush=True)
# Left high moments: discard the later positive interval, known to start after 1/3.
NL=80
leftlo=bound(Gs[NL])[0]
assert leftlo > Mtot*F(2,3)**(NL-2)
for i in range(NL):assert sg(Gs[i])==('+' if i<2 or i>=13 else '-')
# Right high moments: discard the earlier negative interval, known to end before 4/5.
Rs=[add(add(Fs[j],mult(Fs[j+1],-2)),Fs[j+2]) for j in range(N-1)]
NR=80
righthi=bound(Rs[NR])[1]
assert -righthi > Mtot*F(4,5)**NR
assert all(sg(Rs[i])=='-' for i in range(NR))
print('left dominance',float(leftlo),float(Mtot*F(2,3)**(NL-2)),'right',float(-righthi),float(Mtot*F(4,5)**NR),flush=True)
# A strictly negative actual phase witness on the negative axis.
def value_box(w,n=100):
 a=(Q(0),Q(0))
 for j in range(n):
  a=add(a,mult(Gs[j],Q(w)**j/factorial(j)))
 ll,hh=bound(a)
 err=Mtot*Q(11,4)**w*Q(w)**n/factorial(n)
 # G polynomial interval is conditional on K>=1.  A negative upper on polynomial
 # normalized by K is also a valid upper before normalizing the analytic tail.
 return ll,hh,err
ll,hh,err=value_box(13)
assert hh+err<-7
print('certified actual G(-13)<',float(hh+err),flush=True)
print('mixed-sign density actual full-real three-root phase benchmark verified',flush=True)
