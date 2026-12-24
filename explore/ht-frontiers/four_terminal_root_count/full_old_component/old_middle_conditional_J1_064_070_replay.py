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



Ms=[]
for m in range(4):
 num=s.cancel(sum((-1)**j*factorial(j)//factorial(m)*x**(m+3-j)*u.as_expr() for j,u in enumerate(U) if j>=m))
 fac=3 if m==0 else 4
 Ms.append(s.Poly(s.cancel(num/x**fac),x,z,k))
p0=Ms[0].as_expr(); A0=s.factor(p0.subs(x,0))


qy=(1+z)*k
def DL(p):
 return s.cancel(s.diff(p,x)+(-1/(2*x)+1/(2*(1-x))+3*qy/(2*(1-qy*x)))*p)
expr=Ms[0].as_expr()/x
for m in range(1,4):
 p=Ms[m].as_expr()
 for _ in range(m):p=DL(p)
 expr+=p
N=s.Poly(s.cancel(expr*(1-x)**3*(1-qy*x)),x,z,k)
print('regular localized density numerator degree',N.degree(x),len(N.terms()),flush=True)
assert s.expand(N.as_expr().subs(x,0)+A0*(qy-1))==0
a,d,y=s.symbols('a d y')
HH=s.Poly(s.expand(N.as_expr().subs({z:1-a,k:(1-d)/2})),a,d)
print('density order valuations',min(i+j for (i,j),c in HH.terms()), 'norm',sum(map(abs,s.Poly(HH.as_expr(),x,a,d).coeffs())),flush=True)

W,dd=s.symbols('W dd')
qstar=s.Poly(s.expand(HH.as_expr().subs({x:1-a*W,d:a*dd})),a)
assert min(i[0] for i,c in qstar.terms())==7

from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
H=s.Poly(s.cancel(qstar.as_expr()/a**7),W,a,dd)
Z=s.Rational
def iv(x):return x if isinstance(x,tuple) else (F(x),F(x))
def add(a,b):
 a,b=iv(a),iv(b);return (a[0]+b[0],a[1]+b[1])
def mul(a,b):
 a,b=iv(a),iv(b);t=[x*y for x in a for y in b];return min(t),max(t)
def inv(a):
 a=iv(a);assert a[0]*a[1]>0;return 1/a[1],1/a[0]
def pwp(a,n):
 if n<0:return pwp(inv(a),-n)
 a=iv(a);assert a[0]>=0;return a[0]**n,a[1]**n
def total(v):
 out=iv(0)
 for w in v:out=add(out,w)
 return out
def bc(poly,sy,box):
 pp=s.Poly(poly,*sy)
 for v,(a,b) in zip(sy,box):
  pp=s.Poly(pp.as_expr().subs(v,Z(a)+(Z(b)-Z(a))*v),*sy)
 deg=pp.degree_list();a={i:F(c) for i,c in pp.terms()}
 out=[]
 for I in product(*(range(d+1) for d in deg)):
  out.append(sum(c*F.prod(comb(j,k) for j,k in zip(I,e))/F.prod(comb(d,k) for d,k in zip(deg,e)) for e,c in a.items() if all(x<=y for x,y in zip(e,I))))
 return min(out),max(out)
# F has no .prod; integer product helper.
from math import prod
def bc(poly,sy,box):
 pp=s.Poly(poly,*sy)
 for v,(a,b) in zip(sy,box):
  pp=s.Poly(pp.as_expr().subs(v,Z(a)+(Z(b)-Z(a))*v),*sy)
 deg=pp.degree_list();co={i:F(c) for i,c in pp.terms()}
 out=[]
 for I in product(*(range(d+1) for d in deg)):
  out.append(sum(c*F(prod(comb(j,k) for j,k in zip(I,e)),prod(comb(d,k) for d,k in zip(deg,e))) for e,c in co.items() if all(x<=y for x,y in zip(e,I))))
 return min(out),max(out)

def log_bounds(n):
 n=F(n);m=0
 while n>=2:n/=2;m+=1
 while n<1:n*=2;m-=1
 def series(v):
  u=(v-1)/(v+1)
  p=sum(2*u**(2*j+1)/F(2*j+1) for j in range(40))
  return p,p+2*u**81/(81*(1-u*u))
 a,b=series(n);c,d=series(F(2))
 return (a+m*c,b+m*d) if m>=0 else (a+m*d,b+m*c)
def gamma_lower(eps):
 return 2/(log_bounds(16/eps)[1]+eps)-eps/(1-eps)
def gamma_upper(eps):
 q=1-eps;L=log_bounds(16/eps)[0];M=log_bounds(1/eps)[1]
 K=L-eps*(3+M);E=2+eps*(2/q+M/2)
 return (E/K-eps)/q

# extra endpoint pin restriction from exact F and elementary elliptic upper bound
aa,du,gg=s.symbols('aa du gg')
FF=6*du**2*aa**3-28*du**2*aa**2+38*du**2*aa-12*du**2-5*du*aa**2+13*du*aa-4*du+gg*(-6*du**2*aa**3+28*du**2*aa**2-34*du**2*aa+12*du**2+5*du*aa**2-19*du*aa+14*du+aa-2)-aa+1
ggmax=F(27,100)
assert gamma_upper(F(76,10000))<ggmax
assert bc(FF,(aa,du,gg),((F(0),F(1,100)),(F(23,100),F(26,100)),(F(0),ggmax)))[1]<0


A=112*k**2*z**3 - 32*k**2*z**2 + 8*k**2*z - 40*k**2 - 60*k*z**3 - 10*k*z**2 -12*k*z +34*k+15*z**2+6*z-9
B=-(z+1)*(224*k**3*z**3-64*k**3*z**2-80*k**3*z+16*k**3-120*k**2*z**3-48*k**2*z**2+204*k**2*z-84*k**2+45*k*z**2-140*k*z+71*k+30*z-18)
q=(1+z)*k
# Verify explicit row by exact beta total derivative reductions on U0.
poly=U[0].as_expr()
for j in range(s.degree(poly,x)-2,-1,-1):
 Rj=(j+s.Rational(1,2))*x**j-(j+1+j*q)*x**(j+1)+q*(j+s.Rational(1,2))*x**(j+2)
 poly=s.cancel(poly-s.Poly(poly,x).nth(j+2)*Rj/(q*(j+s.Rational(1,2))))
ap,bp=s.Poly(poly,x).nth(0),s.Poly(poly,x).nth(1)
assert s.cancel((ap+bp/q)/(1-q)-bp/q-(1-k)**2*A/(3*k))==0
assert s.cancel(-(q*ap+bp)/(1-q)-(1-k)**2*B/(3*k))==0

TL,TH=F('.64'),F('.70');BL,BH=F('1.265'),F('1.2968')
SMIN,SMAX=F('5.54'),F('6.77')
AL,AH=1-1/BL,1-1/BH
DL,DH=(1-TH)/(1+TH)/AH,(1-TL)/(1+TL)/AL
VL,VH=F('.11'),F('.30')
qphy=((1+1/BH)*TL/(1+TL),(1+1/BL)*TH/(1+TH))
assert SMAX*VH<=F('2.04')
assert F(11,4)**8/(1-F('.08'))**2 < 128**2*(1-2*VH)
@lru_cache(None)
def ipval(p,Q):
 assert p>=2
 th=Q/(1+Q);r=1/(1+Q);a=F(1);I=1/F(2*p+1)
 for l in range(1,101):
  a*=th*F(p+l-2,l);I+=a/(2*p+2*l+1)
 rat=th*F(p+99,101)
 assert rat<1
 err=a*rat/(1-rat)/(2*p+203)
 return 2*r**p*I,2*r**p*(I+err)
@lru_cache(None)
def iprange(p,Ql,Qh):
 if p>=2:
  lower=ipval(p,Qh)[0]*(1+Ql)/(1+Qh)
  upper=ipval(p,Ql)[1]*(1+Qh)/(1+Ql)
  return lower,upper
 r=(1/(1+Qh),1/(1+Ql));th=(Ql/(1+Ql),Qh/(1+Qh))
 co=total(mul(F(2*comb(1-p,m)*(-1)**m,2*p+2*m+1),pwp(th,m)) for m in range(2-p))
 return mul(pwp(r,p),co)
hpw=s.Poly(H.as_expr(),W)
ct=[]
for j in range(hpw.degree()+1):
 p=s.Poly(hpw.nth(j),a,dd)
 terms=p.terms()
 da,db=tuple(max(0,int(v)) for v in p.degree_list()) if not p.is_zero else (0,0)
 de0=lcm(*(int(v.q) for ind,v in terms))
 ct.append((da,db,de0,[(i,k,int(v*de0)) for (i,k),v in terms if v]))
@lru_cache(None)
def bc_each(al,ah,dl,dh):
 out=[]
 for da,db,d0,cs in ct:
  Ta,da0=transf(da,s.Rational(al),s.Rational(ah))
  Td,dd0=transf(db,s.Rational(dl),s.Rational(dh))
  vals=[sum(c*ra[i]*rd[k] for i,k,c in cs) for ra in Ta for rd in Td]
  out.append((F(min(vals),d0*da0*dd0),F(max(vals),d0*da0*dd0)))
 return out
@lru_cache(None)
def qpin(al,ah,dl,dh):
 z=(1-ah,1-al);k=((1-ah*dh)/2,(1-al*dl)/2)
 q=mul(add(1,z),k)
 sep=mul(add(add(F(1,2),(dl,dh)),mul(-F(1,2),mul((al,ah),(dl,dh)))),inv(q))
 return q,sep
SCALE=2**60
def rounded(a):
 lo,hi=a
 return F(lo*SCALE//1,SCALE),-F((-hi)*SCALE//1,SCALE)
raw_add,raw_mul=add,mul
def add(a,b):return rounded(raw_add(a,b))
def mul(a,b):return rounded(raw_mul(a,b))

N=33
@lru_cache(None)
def jet(Vl,Vh,ll,lh):
 a=[mul(F(comb(2*j,j),4**j),pwp((Vl,Vh),j)) for j in range(N+1)]
 return [total(mul(a[j],mul(F(1,factorial(n-j+1)),pwp((ll,lh),n-j))) for j in range(n+1)) for n in range(N+1)]
def direct(al,ah,dl,dh,Vl,Vh):
 q,sv=qpin(al,ah,dl,dh)
 q=(max(q[0],qphy[0]),min(q[1],qphy[1]))
 if q[0]>q[1]: return F(-1)
 Ql,Qh=mul(mul(q,inv(add(1,mul(-1,q)))),(Vl,Vh))
 assert Ql>0 and Qh<1
 tau=mul((Vl,Vh),inv((al,ah)))
 cc=bc_each(al,ah,dl,dh)
 pp=[mul(c,pwp(tau,j)) for j,c in enumerate(cc)]
 B=jet(Vl,Vh,SMIN*Vl,SMAX*Vh)
 J=[iprange(p,Ql,Qh) for p in range(-2,len(pp)+N-2)]
 out=total(mul(pp[j],total(mul(B[n],J[j+n]) for n in range(N+1))) for j in range(len(pp)))
 tail=F(256,2**(N+1))*sum(max(map(abs,c)) for c in pp)
 return out[1]+tail
# Physical supports: t within this pin envelope, and late density zero after the isolated
# late maximum x>=.68 but before x=.85, both from separate exact density replay.
grid=[((AL,AH),(DL,DH),(VL,VH),0)]
ok=[];pruned=0
while grid:
 (al,ah),(dl,dh),(vl,vh),k=grid.pop()
 if ah*dh<(1-TH)/(1+TH) or al*dl>(1-TL)/(1+TL):
  pruned+=1;continue
 u=direct(al,ah,dl,dh,vl,vh)
 if u<0:
  ok.append(u)
  if len(ok)%50==0:print('progress',len(ok),len(grid),flush=True)
  continue
 if k>=16:print('failed',al,ah,dl,dh,vl,vh,float(u));assert False
 # V affects Q directly and the phase jet: preferentially bisect V and D.
 axis=[2,1,2,0,1][k%5]
 arr=[(al,ah),(dl,dh),(vl,vh)]; x,y=arr[axis]; m=(x+y)/2
 for l,h in [(x,m),(m,y)]:
  a1=arr.copy();a1[axis]=(l,h);grid.append((*a1,k+1))
print('conditional J1 pass',len(ok),pruned,float(max(ok)),flush=True)

