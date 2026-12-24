# Four-terminal discriminant exclusion through 0.78

This is the closed time-band extension `[19/25,39/50]` of the same physical source family and sign/shape theorem as [the 0.76 certificate](FOUR_TERMINAL_DISCRIMINANT_SEVENTY_SIX.md), without changing the kinetic or source data. The result excludes finite real multiple roots throughout this band in the validated source domain. It does not identify the first value beyond the band.

All **97** selected finite-density rectangles passed an independent exact replay. Their rational refinement has **360** open atoms counted exactly once. The eight scaled density cells and all 23 actual positive-source witnesses independently passed. On the entire finite rectangle, the degree-six Bernstein shape coefficient signs are `+---?++`, with the single unspecified fourth-index coefficient unrestricted; either sign produces two variations. For the upper finite boxes the useful improvement is to combine the two contributions to a signed tail before interval evaluation: integrate the rational numerator (W(x)A(x)+C_{mathrm{bar}}(x)) against its common positive measure on the Fubini interval. A wider admissible left support gives strict mass comparison in the highest corner. This is a signed bound, not a claim that both pieces have a fixed sign separately.

The immutable source arrays and their exact regeneration come from the [0.76 certificate](FOUR_TERMINAL_DISCRIMINANT_SEVENTY_SIX.md). The tightened finite-phase omission bound uses `(2m+1)[binom(2m,m)/4^m]^2` decreasing in (m) and the exact (m=121) value; this yields upper remainders 31.120799696 and 0.067704339 for phases 18 and 12, both below the verified witness cap 32. An inherited status string can still mention the older 7/10 source check, but the actual rational endpoints in the regenerated source code are 19/25 and 39/50.

## Replay

Use the pinned source-array generator `regenerate_inputs.py` from the earlier certificate to create the directory `inputs`. Save the four blocks below under the displayed filenames. The scripts require Python 3 and SymPy; all claimed signs are in directed rational arithmetic.

```sh
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python stage.py 78 checks
python density.py plain_low plain_high0 plain_high1
python density.py plain_high2 plain_high3 joint_high2_gap
python density.py plain_high4 joint_high4_top joint_high4_gap
python scaled.py 78
python checks/source_early.py inputs/scaled_raw.json
python checks/source_late.py inputs/scaled_raw.json
python checks/beta.py inputs/scaled_u.json
python checks/source12.py inputs/phase12.json
python checks/source18.py inputs/phase18.json
```

Expect independent finite group pass counts of 35, 29, and 33, with no unresolved rectangles. The exact tiling checks execute before the per-leaf checks.

## `density.py`

```python
import sympy as s
from sympy.polys.rings import ring
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,comb,isqrt
from itertools import product
r,Tau,bs=s.symbols('r tau b')
K=s.QQ.frac_field(r,Tau,bs); R,y,E=ring('y,E',K)
rr=K.gens[0]; sc=K.convert; b=K.gens[2]; c=1/K.gens[1]; P=1+sc((1+b)/(c-1))*rr; k0=sc((1+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):
  return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero; z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(1+b)+y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 pol=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-1)+E*y*rr/((b-1)*(c-1)))/P,s.Rational(1,2)))
 pol=mul(pol,bp((y-E)/(2*b),s.Rational(-5 if sg=='C' else -3,2)))
 pol=mul(pol,-(b*b-1+E*y)*(1-rr)**2/(2*b)) if sg=='C' else -pol/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  h=pol.get((i,j),K.zero)/sc(factorial(l))
  if sg=='C':out[l]+=h
  else:out[l]+=(1+2*l)*h;out[l+1]+=2*k0*h
  pol=mul(pol,kap)
 return out
vs=[K.zero]*5
for i,j,sg,wt in ((0,1,'C',-4*b*b),(1,2,'C',-sc(s.Rational(8,3))*b**4),(0,0,'H',sc(s.Rational(2,3))*b*b)):
 for l,h in enumerate(jet(i,j,sg)):vs[l]+=wt*h
assert vs[-1]==0
x,t=s.symbols('x t')
V=[s.factor(v.as_expr().subs(Tau,t/bs)) for v in vs[:-1]]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t)
p=x*(1-x)*L
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(p,x)/(2*p))
A=s.factor(sum((-1)**j*factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
Z,den=s.fraction(s.factor(d(B)-A))
assert s.factor(den-96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2)==0
Cbar=s.cancel((1-x)**2*B)
Af=s.fraction(A); Bf=s.fraction(B); Cf=s.fraction(Cbar)
u,v,w=s.symbols("u v w")
def box(expr,xlo,xhi,deg=None):
 Q=s.Poly(expr.subs({x:s.Rational(xlo)+s.Rational(xhi-xlo)*u,t:s.Rational(TL)+s.Rational(TH-TL)*v,bs:s.Rational(BL)+s.Rational(BH-BL)*w},simultaneous=True),u,v,w)
 deg=deg or tuple(max(j,0) for j in Q.degree_list())
 a={i:F(z) for i,z in Q.terms()}
 for k,dg in enumerate(deg):
  a={i:sum(a.get(i[:k]+(j,)+i[k+1:],0)*F(comb(i[k],j),comb(dg,j)) for j in range(i[k]+1)) for i in product(*(range(g+1) for g in deg))}
 return a,deg
@lru_cache(None)
def coeff(N,D):
 np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)
 G=[max(0,i,j) for i,j in zip(np.degree_list(),dp.degree_list())]
 a,g=box(N,XBASE,F(1),G); b,_=box(D,XBASE,F(1),G)
 return [[(a[i,j,k],b[i,j,k]) for i in range(g[0]+1)] for j,k in product(range(g[1]+1),range(g[2]+1))]
def cut(seq,p,side):
 out=[seq[0] if side else seq[-1]]
 while len(seq)>1:
  seq=[((1-p)*a+p*c,(1-p)*b+p*d) for (a,b),(c,d) in zip(seq,seq[1:])]
  out.append(seq[0] if side else seq[-1])
 return out if side else out[::-1]
def cells(l,h,n):
 return ((l+(h-l)*F(i,n),l+(h-l)*F(i+1,n)) for i in range(n))
def rat(g,l,h,dep):
 assert XBASE<=l<=h<=1
 C=coeff(*g)
 for a,b in cells(l,h,1<<dep):
  H=(b-XBASE)/(1-XBASE); L=(a-XBASE)/(1-XBASE); R=[]
  for row in C:
   P=cut(row,H,True); Q=cut(P,L/H,False) if H else P
   assert min(d for _,d in Q)>0,'directed denominator'
   R.extend(n/d for n,d in Q)
  yield a,b,min(R),max(R)
S=10**15
def sq(x):
 n=isqrt(x.numerator*S*S//x.denominator)
 return F(n,S),F(n+1,S)
def mu(a,b):
 A,B=sq(1-a),sq(1-b)
 return max(0,2*(A[0]-B[1])),2*(A[1]-B[0])
def Lp(x,c):return 1+c*(1-x)
def xL(a,b):
 v=(1+cmax)/(2*cmax)
 lo=min(a*Lp(a,cmin),b*Lp(b,cmin))
 hi=max(a*Lp(a,cmax),b*Lp(b,cmax),v*Lp(v,cmax) if a<=v<=b else 0)
 return lo,hi
def pden(a,b):return sq(b*(1-b)*Lp(b,cmin))[0],sq(a*(1-a)*Lp(a,cmax))[1]
@lru_cache(None)
def prim():
 tab=[]
 for l,h,_,Ahi in rat(Af,ORG,F(1),DEPTH):
  a,b=xL(l,h)
  hi=Ahi/(sq(a)[0] if Ahi>=0 else sq(b)[1])
  hi=F(-((-hi*S).__floor__()),S)
  m=mu(l,h)
  tab.append((l,h,hi,hi*(m[1] if hi>=0 else m[0])))
 return tab
def bound(u,v):
 I=F(0)
 for l,h,a,full in prim():
  if l>=v:I+=full;continue
  if h>v:
   m=mu(v,h);I+=a*(m[1] if a>=0 else m[0])
  z,y=max(l,u),min(h,v)
  if z<y and a>0:I+=a*mu(z,y)[1]
 _,_,_,Bhi=next(rat(Bf,u,v,0))
 l,h=pden(u,v)
 return I+Bhi/(l if Bhi>=0 else h)
def iw(u,v):
 return ((1-u)**3-(1-v)**3)/3
def i1(u,v):
 f=lambda x:x*x/2-2*x**3/3+x**4/4
 return f(v)-f(u)
def mass(aa,bb):
 W=lambda x:iw(aa,min(x,bb))
 def term(u,v,c,prim):
  l,h=xL(u,v); w=W if prim else lambda z:F(1)
  return (-c)*w(u)*mu(u,v)[0]/sq(h)[1] if c<=0 else (-c)*w(v)*mu(u,v)[1]/sq(l)[0]
 return sum(term(u,v,c,True) for a,b in ((aa,bb),(bb,F(1))) for u,v,_,c in rat(Af,a,b,6))+sum(term(u,v,c,False) for u,v,_,c in rat(Cf,aa,bb,6))
AC=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BC=-bs**3*t*t-2*bs**3*t-bs**3-12*bs*bs*t*t+10*bs*bs*t+6*bs*bs+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
q0=F(19,24); an=[F(comb(2*j,j),4**j)**2*q0**j for j in range(40)]
assert sum(n*F(2*j+1,2*j+2) for j,n in enumerate(an))>F(59,100)*(sum(an)+q0**40/(1-q0))
def check(a,b,l,h,baseLo,baseHi,Lend,Lstart,Xfloor,heightOrigin,depth,step,maxStep):
 global BL,BH,TL,TH,cmin,cmax,XBASE,ORG,DEPTH
 XBASE,ORG,DEPTH=F(Xfloor),F(heightOrigin),depth
 la=F(Lstart); assert XBASE<=ORG<1 and XBASE<=la<1
 BL,BH,TL,TH=a,b,l,h
 cmin=(BH+1)*TL/(BH-TL);cmax=(BL+1)*TH/(BL-TH)
 qcell=(1+1/BH)*TL/(1+TL)
 assert qcell>=q0
 mlo=F(59,100)
 if MODE.startswith('joint'):
  a=[F(comb(2*k,k),4**k)**2*qcell**k for k in range(50)]
  m0=sum(w*F(2*k+1,2*k+2) for k,w in enumerate(a))/(sum(a)+qcell**50/(1-qcell))
  mlo=F((10**6*m0).__floor__(),10**6)
 assert min(box(BC,F(0),F(0))[0].values())>0 and min(box(AC+mlo*BC,F(0),F(0))[0].values())>0,'C sign guard'
 coeff.cache_clear();prim.cache_clear()
 lo,hi=map(F,(baseLo,baseHi))
 for pivot in (lo-F(i)*F(step) for i in range(maxStep)):
  if min(box(-Z,pivot,pivot)[0].values())>0 and bound(pivot,pivot)<0:
   lo=pivot;break
 else:raise AssertionError('left geometry')
 for pivot in (hi+F(i,1000) for i in range(10)):
  if min(box(Z,pivot,pivot)[0].values())>0 and bound(pivot,pivot)<0:
   hi=pivot;break
 else:raise AssertionError('right geometry')
 @lru_cache(None)
 def at(u):return bound(u,u)
 def charge(u,v):
  E=bound(u,v)*iw(u,v)
  if E<=0:return F(0)
  _,_,l,h=next(rat((-Z,-den),u,v,0))
  dl,dh=pden(u,v)
  m=l/(dh if l>=0 else dl); M=h/(dl if h>=0 else dh)
  assert m<=M
  A,B=at(u)-M*u,M; C,D=at(v)-m*v,m
  cuts=sorted(set([u,v]+[-a/b for a,b in ((A,B),(C,D),(A-C,B-D)) if b and u<-a/b<v]))
  acc=F(0)
  for l,h in zip(cuts,cuts[1:]):
   p=(l+h)/2; a,b=(A,B) if A+B*p<=C+D*p else (C,D)
   if a+b*p>0:acc+=a*iw(l,h)+b*i1(l,h)
  assert acc>=0
  return min(acc,E)
 P=sum(charge(u,v) for u,v in cells(lo,hi,104))
 assert ORG<=lo
 lb=min(F(Lend),lo-F(1,1000))
 assert la<lb<lo<hi<1
 lm=mass(la,lb); rm=mass(hi,F(1))
 print('geometry exact',lo,hi,la,lb,'margins floors',(10**12*(lm-P)).__floor__(),(10**12*(rm-P)).__floor__(),flush=True)
 def shortcut(U,V,grow,decay):
  if U<=0 or V<=0:return False
  V=min(V,grow*U/decay)
  assert grow*U>=decay*V
  return U+V>P
 leftOK=lm>P;rightOK=rm>P
 if not leftOK:
  for gap in map(F,['.005','.01','.02','.03','.04','.05','.07']):
   end=lo-gap
   if la<end<=lb and shortcut(mass(la,end),rm,gap,1-lo):
    leftOK=True;print('MIXED NEGATIVE HALF PASS',end,flush=True);break
 if not rightOK:
  for gap in map(F,['.005','.01','.02','.025','.03']):
   begin=hi+gap
   if begin<1 and shortcut(mass(begin,F(1)),lm,gap,hi-la):
    rightOK=True;print('MIXED POSITIVE HALF PASS',begin,flush=True);break
 assert leftOK and rightOK,('tail mass',leftOK,rightOK)
 return True



plain_mass=mass
def mass(aa,bb):
 W=lambda x:iw(aa,min(x,bb))
 c=(1-aa)**3
 def term(u,v,n,case):
  l,h=xL(u,v)
  if case==0:ML,MH=mu(u,v)
  elif case==1: ML,MH=[z*W(bb) for z in mu(u,v)]
  else:raise RuntimeError(case)
  return (-n)*ML/sq(h)[1] if n<=0 else (-n)*MH/sq(l)[0]
 G=s.fraction(s.cancel((s.Rational(c)-(1-x)**3)*A/3+Cbar))
 return sum(term(u,v,n,0) for u,v,_,n in rat(G,aa,bb,6))+sum(term(u,v,n,1) for u,v,_,n in rat(Af,bb,F(1),6))

joint_mass=mass
import sys
from collections import Counter
allrows=[row.split() for row in open('cells.txt') if row.strip()]
assert len(allrows)==len(set(map(tuple,allrows)))==97
l=sorted({F(v) for row in allrows for v in row[1:3]})
m=sorted({F(v) for row in allrows for v in row[3:5]})
assert (len(l)-1,len(m)-1)==(40,9)
for a,b in zip(l,l[1:]):
 for c,d in zip(m,m[1:]):
  assert sum(F(row[1])<=a<b<=F(row[2]) and F(row[3])<=c<d<=F(row[4]) for row in allrows)==1
assert (l[0],l[-1],m[0],m[-1])==(F(26,25),F(6,5),F(19,25),F(39,50))
allow=set(sys.argv[1:])
count=0
for row in allrows:
 MODE,*vals=row
 if allow and MODE not in allow:continue
 a,b,t0,t1,lo,hi,s0,s1=map(F,vals)
 mass=joint_mass if MODE.startswith('joint') else plain_mass
 if MODE=='plain_low':G=('.60','.83',7,'.0005')
 elif MODE in ('plain_high0','plain_high1','plain_high2'):G=('.50','.60',7,'.001')
 elif MODE in ('plain_high3','plain_high4'):G=('.50','.60',8,'.001')
 elif MODE=='joint_high2_gap':G=('.45','.60',8,'.001')
 elif MODE in ('joint_high4_top','joint_high4_gap'):G=('.35','.57',9,'.001')
 else:raise AssertionError(MODE)
 print('RUN',*row,flush=True)
 check(a,b,t0,t1,lo,hi,s1,s0,*G,1)
 count+=1
assert count
print('COMPLETE EXACT SELECTED COLD',count,sorted(allow),flush=True)
```

## `cells.txt`

```text
plain_low 26/25 209/200 19/25 39/50 233/250 991/1000 21/25 179/200
plain_low 209/200 21/20 19/25 39/50 233/250 991/1000 21/25 179/200
plain_low 21/20 211/200 19/25 39/50 931/1000 991/1000 21/25 179/200
plain_low 211/200 53/50 19/25 39/50 1857/2000 991/1000 21/25 179/200
plain_low 53/50 107/100 19/25 77/100 367/400 989/1000 21/25 447/500
plain_low 53/50 213/200 77/100 39/50 917/1000 989/1000 21/25 447/500
plain_low 213/200 107/100 77/100 39/50 917/1000 989/1000 21/25 447/500
plain_low 107/100 27/25 19/25 153/200 1811/2000 991/1000 21/25 179/200
plain_low 107/100 27/25 153/200 77/100 181/200 991/1000 21/25 179/200
plain_low 107/100 27/25 77/100 31/40 1809/2000 991/1000 21/25 179/200
plain_low 107/100 43/40 31/40 39/50 113/125 991/1000 21/25 179/200
plain_low 43/40 27/25 31/40 39/50 113/125 991/1000 21/25 179/200
plain_low 27/25 109/100 19/25 153/200 1789/2000 991/1000 21/25 223/250
plain_low 27/25 109/100 153/200 77/100 893/1000 991/1000 21/25 223/250
plain_low 27/25 109/100 77/100 31/40 223/250 991/1000 21/25 891/1000
plain_low 27/25 217/200 31/40 39/50 1791/2000 991/1000 21/25 223/250
plain_low 217/200 109/100 31/40 39/50 179/200 991/1000 21/25 223/250
plain_low 109/100 219/200 19/25 153/200 1783/2000 991/1000 21/25 889/1000
plain_low 109/100 219/200 153/200 77/100 1781/2000 991/1000 21/25 889/1000
plain_low 109/100 219/200 77/100 31/40 889/1000 991/1000 21/25 111/125
plain_low 109/100 219/200 31/40 39/50 111/125 991/1000 21/25 887/1000
plain_low 219/200 11/10 19/25 153/200 177/200 991/1000 21/25 883/1000
plain_low 219/200 11/10 153/200 77/100 1767/2000 991/1000 21/25 353/400
plain_low 219/200 11/10 77/100 31/40 441/500 991/1000 21/25 881/1000
plain_low 219/200 11/10 31/40 39/50 1761/2000 991/1000 21/25 1759/2000
plain_high0 11/10 89/80 19/25 77/100 77/100 961/1000 551/1000 187/250
plain_high0 89/80 9/8 19/25 77/100 77/100 961/1000 551/1000 187/250
plain_high0 11/10 89/80 77/100 39/50 77/100 961/1000 551/1000 187/250
plain_high0 89/80 9/8 77/100 39/50 77/100 961/1000 551/1000 187/250
plain_high1 9/8 91/80 19/25 77/100 383/500 961/1000 551/1000 93/125
plain_high1 91/80 23/20 19/25 77/100 383/500 961/1000 551/1000 93/125
plain_high1 9/8 91/80 77/100 39/50 383/500 961/1000 551/1000 93/125
plain_high1 91/80 23/20 77/100 31/40 383/500 961/1000 551/1000 93/125
plain_high1 91/80 183/160 31/40 39/50 383/500 961/1000 551/1000 93/125
plain_high1 183/160 23/20 31/40 39/50 383/500 961/1000 551/1000 93/125
plain_high2 23/20 93/80 19/25 153/200 759/1000 961/1000 551/1000 737/1000
plain_high2 23/20 37/32 153/200 77/100 759/1000 961/1000 551/1000 737/1000
plain_high2 37/32 93/80 153/200 77/100 759/1000 961/1000 551/1000 737/1000
plain_high2 93/80 187/160 19/25 153/200 379/500 961/1000 551/1000 737/1000
plain_high2 187/160 47/40 19/25 153/200 741/1000 961/1000 551/1000 737/1000
plain_high2 93/80 187/160 153/200 77/100 94/125 961/1000 551/1000 737/1000
plain_high2 187/160 47/40 153/200 77/100 367/500 961/1000 551/1000 733/1000
plain_high2 23/20 37/32 77/100 31/40 759/1000 961/1000 551/1000 737/1000
plain_high2 37/32 93/80 77/100 31/40 759/1000 961/1000 551/1000 737/1000
plain_high2 23/20 37/32 31/40 39/50 759/1000 961/1000 551/1000 737/1000
plain_high2 187/160 75/64 311/400 39/50 92/125 961/1000 551/1000 147/200
plain_high2 75/64 47/40 311/400 39/50 727/1000 961/1000 551/1000 363/500
plain_high3 47/40 189/160 19/25 77/100 721/1000 961/1000 263/500 18/25
plain_high3 189/160 19/16 19/25 77/100 7/10 961/1000 263/500 699/1000
plain_high3 47/40 189/160 77/100 31/40 143/200 961/1000 263/500 357/500
plain_high3 47/40 377/320 31/40 39/50 723/1000 961/1000 263/500 361/500
plain_high3 377/320 189/160 31/40 39/50 713/1000 961/1000 263/500 89/125
plain_high3 189/160 379/320 77/100 31/40 89/125 961/1000 263/500 711/1000
plain_high3 379/320 19/16 77/100 31/40 701/1000 961/1000 263/500 7/10
plain_high3 189/160 379/320 31/40 39/50 351/500 961/1000 263/500 701/1000
plain_high3 379/320 19/16 31/40 311/400 349/500 961/1000 263/500 697/1000
plain_high3 379/320 19/16 311/400 39/50 693/1000 961/1000 263/500 173/250
plain_high4 19/16 191/160 19/25 153/200 691/1000 963/1000 501/1000 69/100
plain_high4 19/16 381/320 153/200 77/100 7/10 963/1000 501/1000 699/1000
plain_high4 381/320 191/160 153/200 77/100 689/1000 963/1000 501/1000 86/125
plain_high4 191/160 383/320 19/25 153/200 689/1000 963/1000 501/1000 86/125
plain_high4 383/320 6/5 19/25 61/80 137/200 963/1000 501/1000 171/250
plain_high4 383/320 6/5 61/80 153/200 17/25 963/1000 501/1000 679/1000
plain_high4 191/160 383/320 153/200 307/400 343/500 963/1000 501/1000 137/200
plain_high4 191/160 383/320 307/400 77/100 17/25 963/1000 501/1000 679/1000
plain_high4 767/640 307/256 123/160 77/100 17/25 963/1000 501/1000 679/1000
plain_high4 19/16 381/320 77/100 31/40 69/100 963/1000 501/1000 689/1000
plain_high4 381/320 191/160 77/100 309/400 343/500 963/1000 501/1000 137/200
plain_high4 381/320 763/640 309/400 31/40 691/1000 963/1000 501/1000 69/100
plain_high4 763/640 191/160 309/400 31/40 343/500 963/1000 501/1000 137/200
plain_high4 19/16 761/640 31/40 311/400 697/1000 963/1000 501/1000 87/125
plain_high4 761/640 381/320 31/40 311/400 173/250 963/1000 501/1000 691/1000
joint_high4_top 767/640 6/5 31/40 311/400 33/50 947/1000 351/1000 659/1000
joint_high4_top 767/640 6/5 311/400 39/50 653/1000 947/1000 351/1000 163/250
joint_high4_gap 383/320 6/5 153/200 307/400 679/1000 947/1000 351/1000 339/500
joint_high4_gap 191/160 383/320 77/100 309/400 17/25 947/1000 351/1000 679/1000
joint_high4_gap 383/320 6/5 77/100 309/400 667/1000 947/1000 351/1000 333/500
joint_high4_gap 383/320 6/5 307/400 123/160 339/500 947/1000 351/1000 677/1000
joint_high4_gap 191/160 383/320 309/400 31/40 337/500 947/1000 351/1000 673/1000
joint_high4_gap 383/320 6/5 309/400 31/40 661/1000 947/1000 351/1000 33/50
joint_high4_gap 383/320 767/640 123/160 77/100 137/200 947/1000 351/1000 171/250
joint_high4_gap 381/320 2291/1920 31/40 311/400 171/250 947/1000 351/1000 683/1000
joint_high4_gap 2291/1920 287/240 31/40 311/400 337/500 947/1000 351/1000 673/1000
joint_high4_gap 287/240 767/640 31/40 311/400 663/1000 947/1000 351/1000 331/500
joint_high4_gap 307/256 6/5 123/160 77/100 341/500 947/1000 351/1000 681/1000
joint_high4_gap 19/16 3047/2560 311/400 39/50 689/1000 947/1000 351/1000 86/125
joint_high4_gap 3047/2560 1527/1280 311/400 39/50 679/1000 947/1000 351/1000 339/500
joint_high4_gap 1527/1280 3061/2560 311/400 39/50 167/250 947/1000 351/1000 667/1000
joint_high4_gap 3061/2560 6129/5120 311/400 39/50 333/500 947/1000 351/1000 133/200
joint_high4_gap 6129/5120 767/640 311/400 39/50 661/1000 947/1000 351/1000 33/50
joint_high2_gap 93/80 187/160 77/100 31/40 751/1000 191/200 451/1000 737/1000
joint_high2_gap 187/160 47/40 77/100 31/40 367/500 191/200 451/1000 733/1000
joint_high2_gap 37/32 93/80 31/40 311/400 759/1000 191/200 451/1000 737/1000
joint_high2_gap 93/80 187/160 31/40 311/400 749/1000 191/200 451/1000 737/1000
joint_high2_gap 187/160 47/40 31/40 311/400 731/1000 191/200 451/1000 73/100
joint_high2_gap 37/32 93/80 311/400 39/50 759/1000 191/200 451/1000 737/1000
joint_high2_gap 93/80 187/160 311/400 39/50 149/200 191/200 451/1000 737/1000
```

## `stage.py`

```python
from pathlib import Path
import base64,gzip,json,sys
payload="ABzY8000000t4+@YjfK;mi;TN^aqhNBoUOThhwJJo{6iwsyma!&Qwye%Ebq0(V|G1q-@Ev{onUofRrfN$#l<$o!VLT!z6%<i;Ii<Iu!o##uugc=JZXJXA3RLy`YS<w9w+kGRsTtvg**hLc6?4B~e_8yv(v>OSH_ha21r*@WLx+^+=E{d=`O4md9RF5iCKF#C}cl5zT63<`vD6V&>V-;3ln__eGYnVpH6tx%cGKG##yum)|{3_|)j+!V7QxO(_c9xJkXD5L+HPW*D8BScmbQC`#RM-B!RyJnC_7M+1N4^MNz8hc@p=4iCnjWe<D4Zw*EckF0SJ40+^_I3ET+cN|aneco%`q+eW;sgq=0SjZ*N^}#Jx3;j~}{6bF+78+WV<=RS%Q|*g<6)a^THCM*lN=Qs{2aYxB-=v|4v<rQiB^&mfWbAnsvpJsgS!|r%q}sI`#z9H@(?W6QmaAnV^o6(9#U!5YvnL*E@tB&qm);4zXVBCabi`WrKCoQ&sT0-JBmwoFaD&w?n_5yFO`D62i!N)*Fx8M<fqSWgw_(!h%gO9v+pwn~GqE+(ltXO{>DXl(U505snDc7Lp0+`#W8>|)9Lgp0>j_qzy4RgMQR;YQmT?kb<X3kxt#-Dz1GC!093sonIgLVh)dqg;c*~_oL!D0TQAwH8c9urnXvm+F{DslI)MXQFnxxch5K~i<tA+I?R8$!3kp#Hzz>5|zR4tCQ<(W%MYF-*@5A@E}dqMB^R32F_%2l3fbkqxPN!G=Fr2%=AsXRy+-H>t1U~*?r8qT5DW22t&7Fu*c)z$e49>&{eIq0wfUNLm3+YYk_w9aqt<U(J)u)T&6lbR`JxL^hn!^Akc9$b#UPqR1?n$FuqfkW$^fjMUn=7Vwia3V>Td7PGd>-v}9-nST}VJ)I<G5X6|IILCT<yzn^ThLc4&GLnoXDc{HsI72RdC_7My{)$wopiMjxrf-&?Jhc@NV7$pQnOO{g2er8%A#ad%-rjIC2HIMEY-zFjN8fz-hZyV_OofGyMP4;R;<#U2Mrv<IFW<{r$I^GP;VO}Y%q{VrezCPSrv%yC7*kB`l6Ct=)W0;`TleFvxy^MJ;Nj=m?pP*x7Hys`oMl+S642#97t^8j6pK!(}*ZtYK=@O(T9dWACwI5UB@!@Y;nQ|=9dqq{uzE?nteE$C{KDe^<kp^;lzQn{X&CySAWrC+TE)w$)}1`@6YH6>oZ&;V2c*}%vxfNg*B1qq^$Z_)OocSotFOIBtgeU^VD{od#A@**`vrcF2*gUwLYF-UA4$fu(l?WLTIfoA3ndo`rEI6fB)Ck{^`D9Z;EV{2ZGywDy4lV@w}eTl3?+pO!gvMef*QT>f>RivczEE_bkT|R%DBTCG3btVGspg#QP$Q`aM4o{hk-veZTKmPH*h+(ReWKMML2@fk37TJveM5S$#Ap)g;=-?czi+sZMn2y4;o_NcAF;<wAB(xJ@?bAPAhh|4`{CzBf+E9D*v_+_ON&SUDB7!lGzRf8VZ?h*UqvuIRZ(g1%92*pth8Nur;39=&8m3WBUxF0G*Gi@-}D%ua7t@2s0NU9)uV?#p|VJ|_rc6yGe1+1A)#yHGc`*ql>z8nV7k0|=f&r55OF&f9ZqrySWQL*|h84Jo4xe~5mZ`fW~3&o1>5hkIIJqf)s~k*m->hB%6F8c5k?%t@sNJfqEJE=Mz1=t<V}1kBiT3=p2P3#kbtNsJhb-gTr%%8=A?lh&Sk{?4_eoEM}WXw;pYn`V4i5TtN+8PPF*@q_UY<5=Ja6hCQy%R@+-Z{Q{(isB#^X<2Aqgag)|UH$yz!dw|$aABI%L#X*1O)^b8VDRWp{A6-JH7RI%sAp6fjoH0nddVbiV<=1}X}hX)8Zz87l0w<v{Y%m2?nJUm!RmW7Kg$C!=cK|XcOnBf38Vkq?auL1R{*cD$hT|fuPDw{hb~2*nm_My`K6A7)t{(Fg!NHom+xdcKWSgmxKth(7t6#81f_T=5<a079tNT1nF!{EmPMe+1;X!z$kU<}5FyA?M9>0JuCuk_$`mKCRMwkfMT?e2S;ygdx_rCTW#&4VfP_Qjl%MeEvHo^SqYKlrJQTT$wB%VVwA{J13-t_*h9$%Kq)yxr(LbHvq)X48c-CviHCJj}hA_V$5m22_xTvB`)di4{J)uMOtn2FUb~jUsOH=2I6^vV1$URl3OK)=D&Zp)woTT&i{YgHh^mG5t%~k%fUf7Tn;?M%N3sm~N)M+IML{*_u0Mt0gu2ih8#`*rZZBiVP1tfU_^Jszdx_p$8gtiU~J#h(hct*1fZb~969n#7qpTfI9ZpsDGx}TEG{Uuv0kQbvE<|W863z%6~B~;|Pyo@PtGEJ<5WCd5h)5@6ud0rqhVux`QlTRbWdr{}RV9|^7r??O|sb9EBj1))p>?NDD>|WQlTCCL{cKh@kbe-0;VUH9q{Q@dcIl?cXN*Q~52<=AQ*XFWwz?|JoN+;f#FV*5PU*dyG4B}`sj)-dFGnaQ2r|Qj`o;7OZiWc#|8l)u94E;Z8*E7;z9zS|z{3zh?3ok}Kz>y#xYO6GksI0|tWyuPvmY$|T_12mDj5VRWdCKM?vQX29_`VN;D+O9eM!~AK0<*GXb>`+A(N({1*R9Yb|7hPUq}KT7z@jBRlXh*etL;3+#*k~f)%vDPj;1Nc;Hj!K43sThdz*x8ajSr;Bt*x4<tAs}BGRSqM6XRilQv*5O|OkZtA@y}<P?FxKxmudkY7dN>WFtNcRpCa1VyM<Q>hFg3p_A}Lmna|*Qp>8Sp?%<4?O@;lPXBUt#+76#rrFRFrD<o>`7`Ct~Zs_p4=qE;0c`@<p3FrAB|d*xteu|6_Dd84&_E0+S>ssS+b#AQ-0TCkX*qgFNvSwkCp#oRZ=`22Y{&duI%ZZOai)O5U0o?aPxxfw_+jCkrk_4w2bXJQ+0j{14fOk4w=HjEWVp*Qm!@xs|66=qbR;xu#f(O3id&t``qi<{%{!C{&+YX`<^q7#{FQ-`%!-^c+bP|I2v+0KqWsKhr|Aek37#7{Q+Rlzf!P|js^R%U_Tb@$AbM>upbNd|DA$;(6t>D>WI@Q&ZuO!xhmmp&Z{1$*LCR0tznldnxUG-F-!IwmZDk<vpJEDyCa(LM{xl^1O@|UJ4ayfp9BmJO%CO%vJ$N_69pD(gVZXERK2`{5Vdtyy}YJXwkmrov(>hCD|@#_tW{R5dX=?mQV_*cnYgyK@oM(Co~@?*X%JJ01Ze}*FHy_nlv~q1m#B%!F;rnu_fSN8;UU{WSoefCfb|~J25^!~l-r)hGKUzeX8nH?S&ja!$O;ikE5$a(SD<S2$3WGs@bY8>U{%AUO~D9L`~eX4BcxPp7RwExv0~c=RjRIZSuyxSFzyFXEn20)ULH#F)otLRhT1NgVf{7x#-7<Hx9C7BALM##t$ov;wNIqV+<Q`>?ayBqP(z2vF7k&1C$I*-Z*eXF@cIL*HylO1us<9+fU(?*2EH{OIHO_D9*&%`W%s#oqS4s$01AQZBziiyI8ZI7ZZ;I1k6E(mkQQ#`ul+S_3)jYJ(fRC=7U{>y`f>pV>L2qZ^WT|XsRiX}MgbN)KYiNmGR;ba^QTT++&+sulU|DqLtP4q>EDp+dN=8RZI!Nn$Wmb_j8q~O6p<b(j3mpH8V@O`(|J%p2XN>?{tOAj|7R$uD(9;o)>-`G>Ox2<hbU$3`ATI;1k<-mAED#>qv7{ZQCOA#<ziXamJ-OIwv<3->DS<*lJNc|e2KSJ<tvOY4sIyyMrECMQC~!mNCr}%;@f8J*FX$~w;0tgsf8-v@D-RP*KS-NxL|VgA)%VxzdvbL0@WfSp?0&fdVXIkR{qjUQ9EN|xI&zvx^X$%6fpuY0$PCqI26)$IrDJ5p)4*v`QfLnObA6MSX79ngr$`7q5;4=G7hV*D%_+Zgm1YMYWFP#aPXp@JzG8PQS}^<BL7*Hirt`=Kp%;uewU6@@vuVBE@M$h714Iecp=(Udyv)veBlLNvMJ+0gR{qoOrp~$|M<YB&nWbh_&X{FdpmFH4@`noBl=z4Ig{whvKo1l_tB4eTPi+kQV|j?q-~I7VZy@MUL7hmq@1j9bvZ7xRhXPrN>U()hVcIhhPyTqkuet%DDLU}^~nvY!C027Tl&gq59{Ml2_?tY7F+YZ(GsI_XSG?&<R|H5nFv$pJH}fXI4<?^SgzSn8VTe8rgrlaywSyn0p6iSG@Ze)ZuV$YO_d)iu&Z%ZY&RHT`e-|Q+;?c-_3VM&8`kaqOKx1AdczQUoDD3x0b;YUVb;r`-B)cj0W+OGulH0Pv0g#=ovH61Ow$Bd<ucNjX*%h89b4|O+tvG~I^IRLfZ^V%OCPS3O%`mL`ijQe;DbL2UC&9_!%SY;NemOb=_(K&C`!~<F)Ss!5YOd8w{iMNXT*kx(6e1JW1T%DXAiS8E|UiDD#~{*M0@A<ogJZ0CT^2rxYRxfNZY;YU7f{N*$opo+uPNy8uP^+8CV^JWJOmMW_ubtD8ic8<d&45*e=c8$~szQ6-sRCvkYq2P?@%$tz8|Vo~k!!YWpJ9i>Fkox@Ys%O_v=?riHFnOHcUj>JZ&GV_~^j3ODobv4)(ZKB=g*M_YVEwv=-oRRn+P$nSDRC1I^uIZb{e+-Covo*?tTUfs=mbOTco%T_fTi@5S07G$1a?o=k`N26xvt>c2}x=QUVHTEmz=Xj|@D{OaxZdc`=$$Ma$cFpFNTh$0DYZNSGZjC1R8%+*#OKnQ&a*;g>l10Zm3SfYWFe|Cy<+-=fulLo-zA|r(L;{PVNjM}+y-0=%Hn?-Ep~bHq)Oujxe&@J|G{|y_PLyfC0v9p-cgjwuohb3Jr261Pbm1CQ>N227p9LXh7)O!*Rm$L6MstR#!zHUIET^alOtC@o+El#wtGxJ+c<}>XRo16%FybZS530yUV?%^Q08|e{!s=TmAOadqfg&)53UiY-NBhh%8ZbvOaa|&pUzh)qrD3ejTJ!RtKo-{4OuGZ_Nwsh8+I&3K-cNXY{omiF+L=qY2EWlAx)b}G(UBa^OGF|HD>7j>kQX3T``h+QD}@WK^x}lRqMQ-5wmN%(i1%2}GE8pqZ4MrvY*R4SRG&oKyRNe;HZ}G~S)ca|b1yvAF^nb*wlk<eLaJV;W+M%pKz#?3<u_ytx^08jIH_8jHYklMmyj@~3bMOUSfRU5w+bV-m<&X$rH<gX0;JWcwn&=W>hlV{vwHplSSU_w!nPcH6~QWkcSNugLgCY*%mGo5i5{ukT4qHoKWsh4Whzi50`4VLS5`kC1R_Ze!0H}1iC1fEONNFjHlgY>&sKLcZ74sq?0+6AI=5mSm(t>Qz?T+1;@%_fJ>uRY?mgn(Bkn!o-hT(~J)+qonmwY~Bbq&;*&~|$e~4!5-)_~M15jK1aa8;J{{U(BIy<F3000"
templates=json.loads(gzip.decompress(base64.b85decode(payload)))
mode=sys.argv[1]; assert mode in ('74','76','78')
out=None if sys.argv[2]=='--dry' else Path(sys.argv[2])
if out is not None:out.mkdir(exist_ok=False)
if mode=='74':
 l,m,h='F(18,25)','F(73,100)','F(37,50)'
 k0,k1,D,Q,cap='F(18,43)','F(37,87)','F(25,3741)','F(629,754)','F(84,100)'
 level=4
elif mode=='76':
 l,m,h='F(37,50)','F(3,4)','F(19,25)'
 k0,k1,D,Q,cap='F(37,87)','F(19,44)','F(25,3828)','F(969,1144)','F(85,100)'
 level=32
else:
 l,m,h='F(19,25)','F(77,100)','F(39,50)'
 k0,k1,D,Q,cap='F(19,44)','F(39,89)','F(25,3916)','F(1989,2314)','F(86,100)'
 level=32
def patch(s,a,b,n=1):
 assert s.count(a)==n,(a,s.count(a),n)
 return s.replace(a,b)
def emit(name,s):
 compile(s,name,'exec')
 if out is not None:
  with (out/(name+'.py')).open('x') as f:f.write(s)
 print(name,len(s),flush=True)
for name in ('source_early','source_late'):
 s=templates[name]
 s=patch(s,'F(17,25),F(69,100),F(7,10)',f'{l},{m},{h}')
 assert 'F(17,25),F(7,10)' in s
 s=s.replace('F(17,25),F(7,10)',f'{l},{h}')
 assert 'F(541,1000)' in s
 emit(name,s)
for name in ('source12','source18'):
 s=templates[name]
 s=patch(s,'k0,k1=F(17,42),F(7,17)',f'k0,k1={k0},{k1}')
 s=patch(s,'delta==F(5,714) and (1+zh)*k1==F(21,26)',f'delta=={D} and (1+zh)*k1=={Q}')
 s=patch(s,'F(81,100)',cap,2)
 s=patch(s,'low>F(1)',f'low>F({level})')
 emit(name,s)
s=templates['beta']
s=patch(s,'for end in (F(7,10),):',f'for end in ({h},):')
s=patch(s,'klo=F(33,83);','klo=F(19,44);' if mode=='78' else 'klo=F(3,8);')
if mode=='78':
 s=patch(s,'  om=sum(', '  aa=243*F(comb(242,121),4**121)**2;assert aa<F(16,25)\n  om=sum(')
 s=patch(s,'*F(2,3)*beta**121','*aa*beta**121')
s=patch(s,'assert E<1',f'assert E<{level}')
s=patch(s,"'PASS' if E<1",f"'PASS source-error<{level}' if E<{level}")
emit('beta',s)
print('COMPLETE RECONSTRUCTED SOURCE CHECKERS',mode)
```

## `scaled.py`

```python
import sympy as s
from sympy.polys.rings import ring
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,comb,isqrt
from itertools import product
r,Tau,bs=s.symbols('r tau b')
K=s.QQ.frac_field(r,Tau,bs); R,y,E=ring('y,E',K)
rr=K.gens[0]; sc=K.convert; b=K.gens[2]; c=1/K.gens[1]; P=1+sc((1+b)/(c-1))*rr; k0=sc((1+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):
  return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero; z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(1+b)+y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 pol=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-1)+E*y*rr/((b-1)*(c-1)))/P,s.Rational(1,2)))
 pol=mul(pol,bp((y-E)/(2*b),s.Rational(-5 if sg=='C' else -3,2)))
 pol=mul(pol,-(b*b-1+E*y)*(1-rr)**2/(2*b)) if sg=='C' else -pol/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  h=pol.get((i,j),K.zero)/sc(factorial(l))
  if sg=='C':out[l]+=h
  else:out[l]+=(1+2*l)*h;out[l+1]+=2*k0*h
  pol=mul(pol,kap)
 return out
vs=[K.zero]*5
for i,j,sg,wt in ((0,1,'C',-4*b*b),(1,2,'C',-sc(s.Rational(8,3))*b**4),(0,0,'H',sc(s.Rational(2,3))*b*b)):
 for l,h in enumerate(jet(i,j,sg)):vs[l]+=wt*h
assert vs[-1]==0
x,t=s.symbols('x t')
V=[s.factor(v.as_expr().subs(Tau,t/bs)) for v in vs[:-1]]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t)
p=x*(1-x)*L
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(p,x)/(2*p))
A=s.factor(sum((-1)**j*factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
Z,den=s.fraction(s.factor(d(B)-A))
assert s.factor(den-96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2)==0

import sys
de,Y=s.symbols('delta Y')
sub={bs:1/(1-de),x:1-de*Y}
Al=s.cancel(de*A.subs(sub,simultaneous=True))
Bl=s.cancel(B.subs(sub,simultaneous=True))
Dl=s.cancel(de*(Z/den).subs(sub,simultaneous=True))
Cbar=s.cancel(Y**2*Bl)
Qexpr=(1-de*Y)*(1+(2-de)*t*de*Y/(1-(1-de)*t))
assert s.cancel((x*L).subs(sub,simultaneous=True)-Qexpr)==0
AC=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BC=-bs**3*t*t-2*bs**3*t-bs**3-12*bs*bs*t*t+10*bs*bs*t+6*bs*bs+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
guards=[s.cancel(q.subs(bs,1/(1-de))) for q in (BC,AC+BC/2)]
which=sys.argv[1] if len(sys.argv)>1 else '76'
loT,hiT=map(F,{'74':('18/25','37/50'),'76':('37/50','19/25'),'78':('19/25','39/50')}[which])
dmax=F(1,26); ymax=F(5,2)
cmin=(2-dmax)*loT/(1-(1-dmax)*loT)
cmax=2*hiT/(1-hiT)
der=hiT*(1+hiT)/(1-hiT)**2
assert cmin-1-2*cmax*dmax*ymax-dmax*der>1
u,v,w=s.symbols('u v w')
def box(expr,deg):
 Q=s.Poly(expr.subs({Y:s.Rational(ymax)*u,t:s.Rational(loT)+s.Rational(hiT-loT)*v,de:s.Rational(dl)+s.Rational(dh-dl)*w},simultaneous=True),u,v,w)
 a={i:F(z) for i,z in Q.terms()}
 for k,dg in enumerate(deg):
  a={i:sum(a.get(i[:k]+(j,)+i[k+1:],0)*F(comb(i[k],j),comb(dg,j)) for j in range(i[k]+1)) for i in product(*(range(g+1) for g in deg))}
 return a
@lru_cache(None)
def coeff(expr):
 N,D=s.fraction(s.cancel(expr))
 sign=F(D.subs({Y:s.Rational(1),de:s.Rational((dl+dh)/2),t:s.Rational((loT+hiT)/2)}))
 assert sign!=0
 if sign<0:N,D=-N,-D
 a,b=s.Poly(N,Y,t,de),s.Poly(D,Y,t,de)
 dg=tuple(max(0,i,j) for i,j in zip(a.degree_list(),b.degree_list()))
 a,b=box(N,dg),box(D,dg)
 return [[(a[i,j,k],b[i,j,k]) for i in range(dg[0]+1)] for j,k in product(range(dg[1]+1),range(dg[2]+1))]
def cut(seq,p,side):
 out=[seq[0] if side else seq[-1]]
 while len(seq)>1:
  seq=[((1-p)*a+p*c,(1-p)*b+p*d) for (a,b),(c,d) in zip(seq,seq[1:])]
  out.append(seq[0] if side else seq[-1])
 return out if side else out[::-1]
def rng(expr,l,h):
 assert 0<=l<=h<=ymax
 H=h/ymax; L=l/ymax; S=[]
 for C in coeff(expr):
  P=cut(C,H,True); Q=cut(P,L/H,False) if H else P
  assert min(d for n,d in Q)>0
  S.extend(n/d for n,d in Q)
 return min(S),max(S)
def cells(l,h,n):
 return ((l+(h-l)*F(i,n),l+(h-l)*F(i+1,n)) for i in range(n))
def rt(x):
 S=10**14;n=isqrt(x.numerator*S*S//x.denominator)
 return F(n,S),F(n+1,S)
def mu(a,b):
 A,B=rt(a),rt(b)
 return max(0,2*(B[0]-A[1])),2*(B[1]-A[0])
def Qd(Y,d,t):
 c=(2-d)*t/(1-(1-d)*t)
 assert cmin<=c<=cmax
 return (1-d*Y)*(1+c*d*Y)
def qlo(Y):return Qd(Y,dl,loT)
def qhi(Y):return Qd(Y,dh,hiT)
@lru_cache(None)
def primitive():
 tab=[]
 for a,b in cells(F(0),ymax,64):
  _,z=rng(Al,a,b)
  z/=rt(qlo(a))[0] if z>=0 else rt(qhi(b))[1]
  tab.append((a,b,z))
 return tab
def dens(u,v):
 I=F(0)
 for l,h,z in primitive():
  w=min(h,u)
  if l<w:I+=z*mu(l,w)[z>=0]
  l,h=max(l,u),min(h,v)
  if l<h and z>0:I+=z*mu(l,h)[1]
 _,z=rng(Bl,u,v)
 return I+z/(rt(u*qlo(u))[0] if z>=0 else rt(v*qhi(v))[1])
def iw(u,v):return (v**3-u**3)/3
def i1(u,v):return (v**4-u**4)/4
def pos_affine_min(u,v,A,B,C,E):
 K=sorted(set([u,v]+[-a/b for a,b in ((A,B),(C,E),(A-C,B-E)) if b and u<-a/b<v]))
 acc=F(0)
 for l,h in zip(K,K[1:]):
  r=(l+h)/2
  a,b=(A,B) if A+B*r<=C+E*r else (C,E)
  if a+b*r>0:acc+=a*iw(l,h)+b*i1(l,h)
 assert acc>=0
 return acc
def mass(a,b):
 W=lambda s:(b**3-max(a,s)**3)/3
 def signed(l,h,c,p):
  w=W if p else lambda z:F(1)
  if c<=0:return (-c)*w(h)*mu(l,h)[0]/rt(qhi(h))[1]
  return (-c)*w(l)*mu(l,h)[1]/rt(qlo(l))[0]
 i=sum(signed(l,h,rng(Al,l,h)[1],True) for k,m in ((F(0),a),(a,b)) for l,h in cells(k,m,32) if l<h)
 j=sum(signed(l,h,rng(Cbar,l,h)[1],False) for l,h in cells(a,b,32))
 return i+j
cuts=[F(0),F(1,200),F(1,100),F(7,400),F(1,40),F(9,320),F(1,32),F(1,28),F(1,26)]
for idx,(dl,dh) in enumerate(zip(cuts,cuts[1:])):
 coeff.cache_clear();primitive.cache_clear()
 print('BEGIN',dl,dh,loT,hiT,flush=True)
 assert all(rng(q,F(1),F(1))[0]>0 for q in guards)
 @lru_cache(None)
 def point(y):return dens(y,y)
 for a in (F(2,5)-F(j,200) for j in range(11)):
  if rng(-Dl,a,a)[0]>0 and point(a)<0:break
 else:raise AssertionError('left geometry')
 b0=(F(11,10) if idx<2 else F(28,25) if idx in (4,5) else F(57,50))
 for b in (b0+F(j,200) for j in range(27)):
  if rng(Dl,b,b)[0]>0 and point(b)<0:break
 else:raise AssertionError('right geometry')
 def charge(u,v):
  U=dens(u,v)
  if U<=0:return F(0)
  l,h=rng(-Dl,u,v)
  sl=rt(u*qlo(u))[0];sh=rt(v*qhi(v))[1]
  m=l/(sh if l>=0 else sl); M=h/(sl if h>=0 else sh)
  assert m<=M
  return min(U*iw(u,v),pos_affine_min(u,v,point(u)-M*u,M,point(v)-m*v,m))
 P=sum(charge(u,v) for u,v in cells(a,b,32))
 LM=mass(F(8,5),F(11,5)); RM=mass(F(0),a)
 assert LM>P and RM>P
 print('exact pivots and floors',a,b,((LM-P)*10**12).__floor__(),((RM-P)*10**12).__floor__(),flush=True)
 print('PASS: scaled density leaf',dl,dh,loT,hiT,flush=True)
print('COMPLETE STANDALONE SCALED',which,flush=True)
```
