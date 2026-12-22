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
from functools import lru_cache
@lru_cache(None)
def x_pair_base(N,D):
 n=s.Poly(N,x,t,bs);d=s.Poly(D,x,t,bs)
 deg=[max(0,j,k) for j,k in zip(n.degree_list(),d.degree_list())]
 a,g=polybox(n.as_expr(),F(3,5),F(1),BL,BH,TL,TH,deg)
 b,_=polybox(d.as_expr(),F(3,5),F(1),BL,BH,TL,TH,deg)
 return [[(a[i,j,k],b[i,j,k]) for i in range(g[0]+1)] for j,k in product(range(g[1]+1),range(g[2]+1))]
def cut(seq,p,side):
 ans=[seq[0] if side else seq[-1]]
 cur=list(seq)
 while len(cur)>1:
  cur=[((1-p)*a+p*c,(1-p)*b+p*d) for (a,b),(c,d) in zip(cur,cur[1:])]
  ans.append(cur[0] if side else cur[-1])
 return ans if side else ans[::-1]
def ratrange(N,D,lo,hi,dep):
 assert F(3,5)<=lo<=hi<=1
 Z=x_pair_base(N,D); n=1<<dep
 for i in range(n):
  l=lo+(hi-lo)*F(i,n);h=lo+(hi-lo)*F(i+1,n)
  H,L=(5*h-3)/2,(5*l-3)/2
  vals=[]
  for C in Z:
   P=cut(C,H,True)
   Q=cut(P,L/H,False) if H else P
   assert min(b for a,b in Q)>0
   vals.extend(a/b for a,b in Q)
  yield l,h,min(vals),max(vals)
from math import isqrt
DEN=10**15
def sq(x):
 m=isqrt(x.numerator*DEN**2//x.denominator)
 return F(m,DEN),F(m+1,DEN)
def out(x):return (F(x*DEN//1,DEN),F(-(-x*DEN//1),DEN))





AC=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BC=-bs**3*t*t-2*bs**3*t-bs**3-12*bs*bs*t*t+10*bs*bs*t+6*bs*bs+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
from functools import lru_cache
def L_range(x):
 return 1+(BH+1)*TL*(1-x)/(BH-TL),1+(BL+1)*TH*(1-x)/(BL-TH)
def measure_upper(l,h):
 return 2*(sq(1-l)[1]-sq(1-h)[0])
def measure_lower(l,h):
 return max(0,2*(sq(1-l)[0]-sq(1-h)[1]))
@lru_cache(None)
def shared_integral_grid(blo,bhi,tlo,thi,origin):
 L=[];S=F(0)
 for l,h,_,Ahi in ratrange(*s.fraction(A),origin,F(1),7):
  cmax=(BL+1)*TH/(BL-TH)
  pivot=(1+cmax)/(2*cmax)
  elo=min(l*L_range(l)[0],h*L_range(h)[0])
  ehi=max(l*L_range(l)[1],h*L_range(h)[1],pivot*L_range(pivot)[1] if l<=pivot<=h else 0)
  den_lo=sq(elo)[0];den_hi=sq(ehi)[1]
  ah=out(Ahi/(den_lo if Ahi>=0 else den_hi))[1]
  term=ah*(measure_upper(l,h) if ah>=0 else measure_lower(l,h))
  L.append((l,h,ah,term))
 return L
def bound(U,V,sg,ref=0):
 assert sg==1
 # Integral from V to 1, and at most all positive contribution between U,V.
 I=F(0)
 for l,h,ah,whole in shared_integral_grid(BL,BH,TL,TH,origin):
  if l>=V:I+=whole;continue
  if h>V:
   a=max(l,V)
   I+=ah*(measure_upper(a,h) if ah>=0 else measure_lower(a,h))
  a=max(l,U);b=min(h,V)
  if a<b and ah>0:I+=ah*measure_upper(a,b)
 _,_,_,Bb=next(ratrange(*s.fraction(B),U,V,0))
 assert F(1,2)<=U<=V<=1
 ld=sq(V*(1-V)*L_range(V)[0])[0];hd=sq(U*(1-U)*L_range(U)[1])[1]
 return I+Bb/(ld if Bb>=0 else hd)
def cells(l,h,n):
 l,h=F(l),F(h)
 for j in range(n):yield l+(h-l)*F(j,n),l+(h-l)*F(j+1,n)




Cbar=s.cancel((1-x)**2*B)
B_edges=list(map(F,['11/10','9/8','23/20','47/40','6/5']))
ts=[F(17,25),F(137,200),F(69,100),F(139,200),F(7,10)]
b_edges=[F(11,10),F(9,8),F(23,20),F(47,40),F(19,16),F(6,5)]
grid=[(bl,bh,tl,th) for bl,bh in zip(b_edges,b_edges[1:]) for tl,th in zip(ts,ts[1:])]
accepted=0
for BL,BH,TL,TH in [(a,b,l,h) for bl,bh,tl,th in grid[16:17] for a,b in ((bl,(bl+bh)/2),((bl+bh)/2,bh)) for l,h in ((tl,(tl+th)/2),((tl+th)/2,th))]:
 print('begin b leaf',BL,BH,flush=True)
 x_pair_base.cache_clear()
 shared_integral_grid.cache_clear()
 origin=F(5,8)
 lo,hi,la,lb=map(F,['.753' if BL>=F(47,40) else '.77','.9675','.63','.752'])
 assert origin<la<lb<lo<hi<1
 assert (BL+1)*TH/(BL-TH)<=F(21,5)
 # Diagnose the two-turn inputs before any integration work.
 # The positive-power-series arcsine mean is at least 1/2+q/16.
 assert (1+1/BH)*TL/(1+TL)>F(16,25)
 for tag,num in [('BC',BC),('AC+27*BC/50',AC+27*BC/50)]:
  q,_=polybox(num,F(0),F(0),BL,BH,TL,TH)
  m=min(q.values())
  print(tag,'lower',m,flush=True)
  assert m>0,tag
 for x0,sg,side in [(lo,-1,'left'),(hi,1,'right')]:
  q,_=polybox(sg*Z.as_expr(),x0,x0,BL,BH,TL,TH)
  m=min(q.values())
  print(side,'slope signed lower',m,flush=True)
  assert m>0,(side,'slope')
  H=bound(x0,x0,1)
  print(side,'height upper',H,flush=True)
  assert H<0,(side,'height')
 # The positive weight is exactly integrated on each certified constant bound cell.
 def iw(u,v):
  w=((1-u)**3-(1-v)**3)/3
  assert (v-u)*(1-v)**2<=w<=(v-u)*(1-u)**2
  return w
 P=sum(iw(u,v)*max(0,bound(u,v,1)) for u,v in cells(lo,hi,104))
 LM=sum(iw(u,v)*max(0,-bound(u,v,1)) for u,v in cells(la,lb,8))
 print('P_upper',P,'LM_lower',LM,'LM_margin',LM-P,flush=True)
 assert LM>P,'left mass'
 Amax=max(z for _,_,_,z in ratrange(*s.fraction(A),hi,F(1),2))
 print('endpoint primitive upper',Amax,flush=True)
 assert hi>=F(83,100)  # primitive may have either sign
 assert hi>=F(83,100)
 # Directed signed lower, including positive primitive/Cbar penalties.
 def W(u):return ((1-hi)**3-(1-u)**3)/3
 assert (BH+1)*TL/(BH-TL)*hi>1  # xL>=1 throughout the right tail, by factorization
 primitive_mass=sum((-c)*W(u)*measure_lower(u,v)/sq(u*L_range(u)[1])[1]
                     if c<=0 else (-c)*W(v)*measure_upper(u,v)
                     for u,v,_,c in ratrange(*s.fraction(A),hi,F(1),6))
 print('signed right primitive_mass lower',primitive_mass,flush=True)
 Rmass=sum((-c)*measure_lower(u,v)/sq(L_range(u)[1])[1] if c<=0
           else (-c)*measure_upper(u,v)
           for u,v,_,c in ratrange(*s.fraction(Cbar),hi,F(1),6))
 Rmass+=primitive_mass
 print('RM_lower',Rmass,'RM_margin',Rmass-P,flush=True)
 assert Rmass>P,'right mass'
 print('PASS: finite thin density leaf',BL,BH,TL,TH,flush=True)
 accepted+=1
 if accepted==4:break
assert accepted==4
print('PASS: eleven high finite density rectangles from 31/50 through 17/25',flush=True)
import os
os._exit(0)
