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


# Floating estimates propose anchors only. Accepted chart conclusions are exact.
from itertools import product
Ar=s.fraction(A);Br=s.fraction(B)
def xmin(expr,U,V,dep=4):
 a,g=polybox(expr,U,V,BL,BH,TL,TH)
 Q=[a]
 for _ in range(dep):
  if min(min(r.values()) for r in Q)>0:break
  Q=[p for a0 in Q for p in split(a0,g,0)]
 return min(min(r.values()) for r in Q)
def lx(x):
 return 1+(BH+1)*TL*(1-x)/(BH-TL),1+(BL+1)*TH*(1-x)/(BL-TH)
def anchor(U,Vmax):
 if xmin(Z.as_expr(),F(0),U)<=0 or xmin(Z.as_expr(),Vmax,F(1))<=0:return None
 integ=F(0)
 for lo,hi,_,Ahi in ratrange(*Ar,U,1,6):
  al=sq(lo*lx(hi)[0])[0];ah=sq(hi*lx(lo)[1])[1]
  ihi=Ahi/(al if Ahi>=0 else ah)
  zlo,zhi=sq(1-hi),sq(1-lo)
  width=(zhi[0]-zlo[1],zhi[1]-zlo[0])
  integ+=out(2*ihi*width[ihi>=0])[1]
 Bhi=next(ratrange(*Br,U,U,0))[3]
 if Bhi>=0:return None
 rho=integ+Bhi/sq(U*(1-U)*lx(U)[1])[1]
 rise=F(0)
 for lo,hi,zlo,_ in xranges(Z.as_expr(),U,Vmax,5):
  ylo=sq(lo*(1-hi)*lx(hi)[0])[0]
  Mlo=min(BL+q*(BL-(BL+1)*hi) for q in (TL,TH))
  dl=96*(BL-1)*(1-hi)**3*Mlo**2*ylo
  rise+=out((hi-lo)*max(0,-zlo)/dl)[1]
 return rho+rise

rows = [["7/5","141/100","0","1/20","63/200","147/200"],["7/5","141/100","1/20","1/10","13/40","147/200"],["7/5","141/100","1/10","3/20","67/200","73/100"],["7/5","141/100","3/20","1/5","69/200","29/40"],["7/5","141/100","1/5","1/4","71/200","18/25"],["7/5","141/100","1/4","11/40","73/200","71/100"],["7/5","141/100","11/40","3/10","37/100","141/200"],["7/5","141/100","3/10","13/40","19/50","7/10"],["7/5","141/100","13/40","7/20","77/200","139/200"],["7/5","281/200","7/20","3/8","79/200","69/100"],["281/200","141/100","7/20","3/8","2/5","137/200"],["7/5","281/200","3/8","2/5","81/200","137/200"],["281/200","141/100","3/8","2/5","41/100","17/25"],["141/100","71/50","0","1/20","8/25","73/100"],["141/100","71/50","1/20","1/10","33/100","29/40"],["141/100","71/50","1/10","3/20","17/50","18/25"],["141/100","71/50","3/20","1/5","71/200","143/200"],["141/100","71/50","1/5","1/4","73/200","141/200"],["141/100","71/50","1/4","3/10","19/50","7/10"],["141/100","71/50","3/10","13/40","79/200","69/100"],["141/100","71/50","13/40","7/20","2/5","137/200"],["141/100","283/200","7/20","3/8","41/100","27/40"],["283/200","71/50","7/20","3/8","21/50","67/100"],["141/100","283/200","3/8","2/5","21/50","67/100"],["283/200","71/50","3/8","2/5","43/100","33/50"],["71/50","143/100","0","1/20","33/100","18/25"],["71/50","143/100","1/20","1/10","17/50","143/200"],["71/50","143/100","1/10","3/20","7/20","71/100"],["71/50","143/100","3/20","1/5","73/200","7/10"],["71/50","143/100","1/5","1/4","3/8","139/200"],["71/50","143/100","1/4","3/10","39/100","137/200"],["71/50","143/100","3/10","13/40","81/200","27/40"],["71/50","143/100","13/40","7/20","83/200","133/200"],["71/50","143/100","7/20","3/8","17/40","33/50"],["71/50","57/40","3/8","2/5","11/25","13/20"],["57/40","143/100","3/8","2/5","9/20","16/25"],["143/100","36/25","0","1/20","17/50","71/100"],["143/100","36/25","1/20","1/10","7/20","141/200"],["143/100","36/25","1/10","3/20","9/25","7/10"],["143/100","36/25","3/20","1/5","3/8","69/100"],["143/100","36/25","1/5","1/4","39/100","17/25"],["143/100","36/25","1/4","3/10","81/200","67/100"],["143/100","36/25","3/10","13/40","17/40","33/50"],["143/100","36/25","13/40","7/20","87/200","13/20"],["143/100","36/25","7/20","3/8","9/20","16/25"],["143/100","287/200","3/8","2/5","93/200","5/8"],["287/200","36/25","3/8","2/5","12/25","61/100"]]
boxes=[]
vals=[]
for row in rows:
 BL,BH,TL,TH=map(F,row[:4]);boxes.append((BL,BH,TL,TH))
 assert F(7,5)<=BL<BH<=F(36,25) and 0<=TL<TH<=F(2,5)
 if len(row)==4:assert xmin(Z.as_expr(),F(0),F(1))>=0
 else:
  U,V=map(F,row[4:6]);m=anchor(U,V)
  assert m is not None and m<0
  vals.append(m)
assert len(boxes)==47
from itertools import combinations
assert all(max(a,e)>=min(b,f) or max(c,g)>=min(d,h) for (a,b,c,d),(e,f,g,h) in combinations(boxes,2))
assert sum((b-a)*(d-c) for a,b,c,d in boxes)==F(2,125)
print('fixed exact low density coverage; largest strict anchor upper bound',float(max(vals)),flush=True)
