# Four-terminal discriminant exclusion through 0.80

This extends the same physical source family and normalization as the [0.78 certificate](FOUR_TERMINAL_DISCRIMINANT_SEVENTY_EIGHT.md) on the closed time band `[39/50,4/5]`. It excludes finite real multiple roots in the established physical source domain. It does not locate a first multiple root.

The finite slab `[26/25,6/5] × [39/50,4/5]` is covered by 64 fixed rectangles. The exact Cartesian refinement has 92 open atoms, each covered once, with common closed faces. The independent exact run accepted 46 ordinary-joint, 2 ordinary-tilted, 8 regular zero-origin-charge, and 8 regular post-origin-charge rectangles. All eight scaled density cells and all 23 true positive-source panels also passed independently.

At the outer edge one cannot simply extend the earlier global concavity or impose a zero positive-origin charge. The rigorous replacement regularizes the primitive before bounding it, controls the initially decreasing height through `x=3/25`, and charges the allowed positive-origin mass to the certified left negative support. The signed middle mass is bounded by endpoint height/derivative tents. For the remaining positive-phase comparison, the recovered lower bound uses the supports and outward-rounded exponential weights of individual negative bins; a separate growing-right tail handles all phases beyond the finite check. The signed variation argument uses actual source witnesses: on the outer slab `b∈[47/40,6/5]` the `-7` source is negative (directed normalized upper `-17517757/10^12`), while the unchanged positive source panels give the opposite sign. No sign is inferred from a failed exploratory enclosure. The 0.80 finite source remainder bounds are below 256 in their respective normalizations.

## Exact replay

Save the five Python blocks below under their displayed filenames. Generate the four input files via `regenerate_inputs.py` in the [0.76 certificate](FOUR_TERMINAL_DISCRIMINANT_SEVENTY_SIX.md). Requires Python 3 and SymPy.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python regenerate_inputs.py --out inputs
python make80.py finite_base.py engines
python engines/ordinary_joint.py 0 23
python engines/ordinary_joint.py 23 46
python engines/ordinary_tilt.py 0 2
python engines/regular_C0zero.py 0 8
python engines/regular_postC.py 0 8
python scaled.py 80
python stage.py 80 checks
python checks/source_early.py inputs/scaled_raw.json
python checks/source_late.py inputs/scaled_raw.json
python checks/beta.py inputs/scaled_u.json
python checks/source12.py inputs/phase12.json
python checks/source18.py inputs/phase18.json
python witness.py inputs/scaled_u.json -7
```

Use the asserted second witness row for the entire outer slab. The unasserted last diagnostic row explores a different, wider time band and is not part of this proof. Some source status strings still mention their original 7/10 template; check the recentered rational bounds printed by the drivers.

## `finite_base.py`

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
q0=F(187,252); an=[F(comb(2*j,j),4**j)**2*q0**j for j in range(40)]
assert sum(n*F(2*j+1,2*j+2) for j,n in enumerate(an))>F(29,50)*(sum(an)+q0**40/(1-q0))
def check(a,b,l,h,baseLo,baseHi,Lend,Lstart,Xfloor,heightOrigin,depth,step,maxStep):
 global BL,BH,TL,TH,cmin,cmax,XBASE,ORG,DEPTH
 XBASE,ORG,DEPTH=F(Xfloor),F(heightOrigin),depth
 la=F(Lstart); assert XBASE<=ORG<1 and XBASE<=la<1
 BL,BH,TL,TH=a,b,l,h
 cmin=(BH+1)*TL/(BH-TL);cmax=(BL+1)*TH/(BL-TH)
 assert (1+1/BH)*TL/(1+TL)>q0
 assert min(box(BC,F(0),F(0))[0].values())>0 and min(box(AC+F(29,50)*BC,F(0),F(0))[0].values())>0,'C sign guard'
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


import sys
from collections import deque
sys.set_int_max_str_digits(0)
how=sys.argv[1]; assert how in ('74high','76high','74low','76low')
T=list(map(F,{'74high':['.72','.725','.73','.735','.74'],'74low':['.72','.725','.73','.735','.74'],'76high':['.74','.745','.75','.755','.76'],'76low':['.74','.745','.75','.755','.76']}[how]))
R=[]
if how.endswith('low'):
 def add(a,b,ts,piv,hi,end):
  assert len(ts)==len(piv)+1
  R.extend((0,-1,F(a),F(b),l,h,(lo,hi,end,'.84','.60','.83',7,'.0005',21)) for l,h,lo in zip(ts,ts[1:],piv))
 if how=='76low':
  for a,b,lo in [('26/25','209/200','.932'),('209/200','21/20','.932'),('21/20','211/200','.931'),('211/200','53/50','.9295')]:
   add(a,b,(T[0],T[-1]),[lo],'.991','.895')
  add('53/50','107/100',(T[0],T[2],T[-1]),['.918','.917'],'.989','.894')
  add('107/100','27/25',T,['.9055','.905','.9045','.904'],'.991','.895')
  add('27/25','109/100',T,['.897','.8965','.896','.8955'],'.991','.892')
  add('109/100','219/200',T,['.894','.8935','.893','.8925'],'.991','.889')
  add('219/200','11/10',T,['.889','.888','.887','.886'],'.991','.883')
 else:
  for a,b,lo in [('26/25','209/200','.933'),('209/200','21/20','.933'),('21/20','211/200','.933'),('211/200','53/50','.9315')]:
   add(a,b,(T[0],T[-1]),[lo],'.991','.895')
  add('53/50','107/100',(T[0],T[2],T[-1]),['.9205','.9195'],'.989','.894')
  add('107/100','27/25',T,['.908']*4,'.991','.895')
  add('27/25','109/100',T,['.8995','.899','.8985','.898'],'.991','.895')
  add('109/100','219/200',T,['.8965','.896','.8955','.895'],'.991','.890')
  add('219/200','11/10',T,['.8915','.8905','.8895','.8885'],'.991','.886')
 assert len(R)==22
else:
 bands=list(map(int,sys.argv[2:])) or list(range(5)); assert len(set(bands))==len(bands) and all(0<=j<=4 for j in bands)
 BB=list(map(F,['11/10','9/8','23/20','47/40','19/16','6/5']))
 G74=[('.77','.965','.75','.64','.60','.625',7,'.0005',21),
 ('.766','.963','.75','.63','.60','.625',7,'.0005',21),
 ('.759','.963','.7475','.627','.60','.625',7,'.0005',21),
 ('.7465','.963','.743','.601','.60','.60',7,'.0005',21),
 ('.7225','.963','.721','.601','.60','.60',8,'.0005',21)]
 G76=[('.77','.961','.748','.551','.50','.60',7,'.001',43),
 ('.766','.961','.744','.551','.50','.60',7,'.001',49),
 ('.759','.961','.737','.551','.50','.60',7,'.001',53),
 ('.746','.961','.726','.526','.50','.60',8,'.001',58),
 ('.743','.963','.719','.501','.50','.60',8,'.001',65)]
 for band in bands:
  a,b=BB[band:band+2];G=(G74 if how=='74high' else G76)[band]
  if how=='74high':
   for u,v in zip(T,T[1:]):
    for l,h in ((a,(a+b)/2),((a+b)/2,b)):
     for p,q in ((u,(u+v)/2),((u+v)/2,v)):
      if band==4 and h==b and q==T[-1]:
       R.extend((0,band,L,H,P,Q,G) for L,H in ((l,(l+h)/2),((l+h)/2,h)) for P,Q in ((p,(p+q)/2),((p+q)/2,q)))
      else:R.append((0,band,l,h,p,q,G))
  else:
   # Start with only two large roots per ratio band; split if exact predicates fail.
   R.extend((0,band,a,b,u,v,G) for u,v in ((T[0],T[2]),(T[2],T[-1])))
jobs=deque(R); unresolved=[]; count=0
while jobs:
 d,band,a,b,l,h,G=jobs.popleft()
 print('RUN',band,d,a,b,l,h,flush=True)
 try:check(a,b,l,h,*G)
 except AssertionError as e:
  if not e.args or (e.args[0] not in ('left geometry','right geometry','directed denominator','C sign guard') and not (isinstance(e.args[0],tuple) and e.args[0][0]=='tail mass')):raise
  print('DIRECTED NONPASS',band,d,a,b,l,h,str(e)[:200],flush=True)
  if how!='76high' or d==5:unresolved.append((band,a,b,l,h));continue
  if d%2==0:
   m=(a+b)/2
   children=[(d+1,band,a,m,l,h,G),(d+1,band,m,b,l,h,G)]
  else:
   m=(l+h)/2
   children=[(d+1,band,a,b,l,m,G),(d+1,band,a,b,m,h,G)]
  jobs.extendleft(reversed(children))
 else:count+=1;print('PASS: finite thin density leaf',a,b,l,h,flush=True)
print('FINISHED',how,count,'unresolved',unresolved,flush=True)
if unresolved:raise SystemExit(1)

```

## `make80.py`

```python
from pathlib import Path
import argparse
from hashlib import sha256
from fractions import Fraction as F
from collections import Counter
P=argparse.ArgumentParser()
P.add_argument('base',type=Path)
P.add_argument('output',type=Path,nargs='?')
P.add_argument('--dry',action='store_true',help='compile only; do not execute checkers or write files')
args=P.parse_args()
B=args.base.read_bytes().split(b'\nimport sys\n')[0]
assert sha256(B).hexdigest()=='d6462d3135c857bacf2f4ee5977ac6c22bc19e792155efc634164d01d9527d42'
BASE=B.decode()
MASS="def mass(aa,bb):\n W=lambda x:iw(aa,min(x,bb))\n c=(1-aa)**3\n def term(u,v,n,case):\n  l,h=xL(u,v)\n  if case==0:ML,MH=mu(u,v)\n  elif case==1: ML,MH=[z*W(bb) for z in mu(u,v)]\n  else:raise RuntimeError(case)\n  return (-n)*ML/sq(h)[1] if n<=0 else (-n)*MH/sq(l)[0]\n G=s.fraction(s.cancel((s.Rational(c)-(1-x)**3)*A/3+Cbar))\n return sum(term(u,v,n,0) for u,v,_,n in rat(G,aa,bb,6))+sum(term(u,v,n,1) for u,v,_,n in rat(Af,bb,F(1),6))\n"
PATCH={"ordinary_joint":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(4,5)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]","ordinary_tilt":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(4,5)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('def check(',\"@lru_cache(None)\\ndef ex(x):\\n if x<0:\\n  a,b=ex(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\n\\ndef check(\")\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")\ns=s.replace(\" assert leftOK and rightOK\",\" if not rightOK:\\n  neg=[]\\n  for a,b in [*cells(la,lb,4),*cells(hi,F(1),8)]:\\n   v=mass(a,b)\\n   if v>0:neg.append((v,a-hi))\\n  def lower(a,b):\\n   return sum(w*ex(q*(a if q>=0 else b))[0] for w,q in neg)-sum(w*ex(q*(b if q>=0 else a))[1] for w,q in pos)\\n  SS=F(16)\\n  while SS<=64 and sum(w*ex(q*SS)[0] for w,q in neg if q>=0)<=P:SS*=2\\n  if SS<=64:\\n   todo=[(F(0),SS,0)];acc=[]\\n   while todo:\\n    a,b,n=todo.pop();v=lower(a,b)\\n    if v>0:acc.append(v);continue\\n    if n==9:break\\n    m=(a+b)/2;todo.extend([(a,m,n+1),(m,b,n+1)])\\n   else:\\n    rightOK=True\\n    print('PHASE-TILTED exact',SS,len(acc),(10**12*min(acc)).__floor__(),flush=True)\\n assert leftOK and rightOK\")","regular_C0zero":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(19,24)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('q0=F(19,24)','q0=F(4,5)').replace('F(29,50)','F(59,100)')\nm=\"def origin_upper(x0):\\n q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(60)]\\n m=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**60/(1-q))\\n assert min(box(BC,0,0)[0].values())>0\\n cont=min(box(AC+F((10**6*m).__floor__(),10**6)*BC,0,0)[0].values())\\n d0=max(0,-cont)*(BH+1)/(96*(BL-TH)*(BL-1))*F(22,7)\\n out=direct_height(x0)\\n print('origin upper', 'C upper', (10**12*d0).__ceil__(), 'D pivot upper',(10**12*out).__ceil__(),flush=True)\\n assert out<0,'origin negative height'\\n return d0*iw(F(0),x0)\\n\\n@lru_cache(None)\\ndef exp_bd(x):\\n if x<0:\\n  a,b=exp_bd(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\ndef mixed_exact(seg,P):\\n if not any(c>0 for _,c in seg):return False\\n def rr(s,n):\\n  l=h=0\\n  for U,c in seg:\\n   a,b=exp_bd(c*s);w=U*c**n\\n   l+=w*(a if w>=0 else b);h+=w*(b if w>=0 else a)\\n  return l,h\\n if rr(0,1)[0]>=0:return rr(0,0)[0]>P\\n l,h=F(0),F(1)\\n while h<=32 and rr(h,1)[0]<0:h*=2\\n if h>32:return False\\n for _ in range(10):\\n  s=(l+h)/2;m,M=rr(s,1)\\n  if m>=0:h=s\\n  elif M<=0:l=s\\n  else:break\\n L=rr(l,0)[0]+min(0,rr(l,1)[0])*(h-l)\\n print('MIX CONVEX positive half min lo/hi',l,h,'margin floor',(10**12*(L-P)).__floor__(),flush=True)\\n return L>P\\n@lru_cache(None)\\ndef reg_table():\\n W=(1-x)*L\\n jj=s.factor(-2*bs**3*(t*t-1)/(3*(t-bs))/W.subs(x,0))\\n Ares=s.fraction(s.cancel(A-jj*(x*s.diff(W,x)-W)/(2*x)))\\n Bres=s.fraction(s.cancel(B-jj*W))\\n T=[]\\n for l,h,_,v in rat(Ares,F(3,40),F(1),8):\\n  a,b=xL(l,h);z=v/(sq(a)[0] if v>=0 else sq(b)[1])\\n  z=F(-((-z*S).__floor__()),S)\\n  m,M=mu(l,h);T.append((l,h,z,z*(M if z>=0 else m)))\\n return Bres,T\\n\\n@lru_cache(None)\\ndef direct_height(x0):\\n Bres,T=reg_table()\\n out=0\\n for l,h,u,v in T:\\n  if l>=x0:out+=v\\n  elif h>x0:\\n   m,M=mu(x0,h)\\n   out+=u*(M if u>=0 else m)\\n _,_,_,bb=next(rat(Bres,x0,x0,0))\\n l,h=pden(x0,x0);return out+bb/(l if bb>=0 else h)\\n\\ndef left_direct(a,b,n=12):\\n return sum(max(0,-max(direct_height(u),direct_height(v)))*iw(u,v) for u,v in cells(a,b,n))\\n\"\na=s.index('def check(')\ns=s[:a]+m+s[a:]\na=s.index(' q=(1+1/BH)*TL/(1+TL);n=',s.index('def check('))\nb=s.index(' coeff.cache_clear()',a)\ns=s[:a]+''' x0=F(3,40)\n V,ds=box(Z,F(0),F(1))\n signs=[(min(v for k,v in V.items() if k[0]==i),max(v for k,v in V.items() if k[0]==i)) for i in range(7)]\n assert all(signs[i][0]>0 for i in (0,5,6)) and all(signs[i][1]<0 for i in (1,2,3)),'two-turn guard'\n assert min(box(Z,x0,x0)[0].values())>0,'origin slope'\n'''+s[b:]\ns=s.replace(' lo,hi=map(F,(baseLo,baseHi))',' reg_table.cache_clear();direct_height.cache_clear()\\n C0=origin_upper(x0)\\n assert C0==0,\"C strict old sign or zero\"\\n lo,hi=map(F,(baseLo,baseHi))')\na=s.index(' lm=mass(la,lb);')\ns=s[:a]+\" lm=left_direct(la,lb); rm=mass(hi,F(1))\\n print('geometry exact',lo,hi,la,lb,'margins floors',(10**12*(lm-P-C0)).__floor__(),(10**12*(rm-P)).__floor__(),flush=True)\\n assert lm>P+C0,'cumulative mass'\\n rightOK=rm>P+C0\\n if not rightOK:\\n  left=[]\\n  rest=C0\\n  for a,b in cells(la,lb,5):\\n   w=left_direct(a,b,3); d=min(rest,w);rest-=d;w-=d\\n   if w:left.append((w,a-hi))\\n  assert rest==0\\n  right=[(w,a-hi) for a,b in cells(hi,F(1),8) if (w:=mass(a,b))>0]\\n  rightOK=mixed_exact(left+right,P)\\n  if not rightOK:\\n   # The origin has already been netted against certified later left masses.\\n   terms=left+right\\n   def lower(aa,bb):\\n    L=sum(w*exp_bd(q*(aa if q>=0 else bb))[0] for w,q in terms)\\n    U=sum(w*exp_bd(q*(bb if q>=0 else aa))[1] for w,q in pos)\\n    return L-U\\n   S=F(16)\\n   while S<=64 and sum(w*exp_bd(q*S)[0] for w,q in right if q>=0)<=P:S*=2\\n   if S<=64:\\n    Q=[(F(0),S,0)];marg=[]\\n    while Q:\\n     a,b,d=Q.pop();v=lower(a,b)\\n     if v>0:marg.append(v);continue\\n     if d==10:break\\n     m=(a+b)/2;Q.extend([(m,b,d+1),(a,m,d+1)])\\n    else:\\n     rightOK=True\\n     print('PHASE-TILTED MASS PASS',S,len(marg), (10**12*min(marg)).__floor__(),flush=True)\\n\\n assert rightOK,'positive half mass'\\n return True\\n\"\ns=s.replace(' np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)', ''' ss=F(D.subs({x:s.Rational((1+XBASE)/2),t:s.Rational((TL+TH)/2),bs:s.Rational((BL+BH)/2)}));assert ss,'center denominator'\n if ss<0:N,D=-N,-D\n np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)''')\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")","regular_postC":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(19,24)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('q0=F(19,24)','q0=F(4,5)').replace('F(29,50)','F(59,100)')\nm=\"def origin_upper(x0):\\n q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(60)]\\n m=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**60/(1-q))\\n assert min(box(BC,0,0)[0].values())>0\\n cont=min(box(AC+F((10**6*m).__floor__(),10**6)*BC,0,0)[0].values())\\n d0=max(0,-cont)*(BH+1)/(96*(BL-TH)*(BL-1))*F(22,7)\\n out=direct_height(x0)\\n print('origin upper', 'C upper', (10**12*d0).__ceil__(), 'D pivot upper',(10**12*out).__ceil__(),flush=True)\\n assert out<0,'origin negative height'\\n return d0*iw(F(0),x0)\\n\\n@lru_cache(None)\\ndef exp_bd(x):\\n if x<0:\\n  a,b=exp_bd(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\ndef mixed_exact(seg,P):\\n if not any(c>0 for _,c in seg):return False\\n def rr(s,n):\\n  l=h=0\\n  for U,c in seg:\\n   a,b=exp_bd(c*s);w=U*c**n\\n   l+=w*(a if w>=0 else b);h+=w*(b if w>=0 else a)\\n  return l,h\\n if rr(0,1)[0]>=0:return rr(0,0)[0]>P\\n l,h=F(0),F(1)\\n while h<=32 and rr(h,1)[0]<0:h*=2\\n if h>32:return False\\n for _ in range(10):\\n  s=(l+h)/2;m,M=rr(s,1)\\n  if m>=0:h=s\\n  elif M<=0:l=s\\n  else:break\\n L=rr(l,0)[0]+min(0,rr(l,1)[0])*(h-l)\\n print('MIX CONVEX positive half min lo/hi',l,h,'margin floor',(10**12*(L-P)).__floor__(),flush=True)\\n return L>P\\n@lru_cache(None)\\ndef reg_table():\\n W=(1-x)*L\\n jj=s.factor(-2*bs**3*(t*t-1)/(3*(t-bs))/W.subs(x,0))\\n Ares=s.fraction(s.cancel(A-jj*(x*s.diff(W,x)-W)/(2*x)))\\n Bres=s.fraction(s.cancel(B-jj*W))\\n T=[]\\n for l,h,_,v in rat(Ares,F(3,40),F(1),8):\\n  a,b=xL(l,h);z=v/(sq(a)[0] if v>=0 else sq(b)[1])\\n  z=F(-((-z*S).__floor__()),S)\\n  m,M=mu(l,h);T.append((l,h,z,z*(M if z>=0 else m)))\\n return Bres,T\\n\\n@lru_cache(None)\\ndef direct_height(x0):\\n Bres,T=reg_table()\\n out=0\\n for l,h,u,v in T:\\n  if l>=x0:out+=v\\n  elif h>x0:\\n   m,M=mu(x0,h)\\n   out+=u*(M if u>=0 else m)\\n _,_,_,bb=next(rat(Bres,x0,x0,0))\\n l,h=pden(x0,x0);return out+bb/(l if bb>=0 else h)\\n\\ndef left_direct(a,b,n=12):\\n return sum(max(0,-max(direct_height(u),direct_height(v)))*iw(u,v) for u,v in cells(a,b,n))\\n\"\na=s.index('def check(')\ns=s[:a]+m+s[a:]\na=s.index(' q=(1+1/BH)*TL/(1+TL);n=',s.index('def check('))\nb=s.index(' coeff.cache_clear()',a)\ns=s[:a]+''' x0=F(3,40)\n V,ds=box(Z,F(0),F(1))\n signs=[(min(v for k,v in V.items() if k[0]==i),max(v for k,v in V.items() if k[0]==i)) for i in range(7)]\n assert all(signs[i][0]>0 for i in (0,4,5,6)) and all(signs[i][1]<0 for i in (1,2,3)),'two-turn guard'\n assert min(box(Z,x0,x0)[0].values())>0,'origin slope'\n'''+s[b:]\ns=s.replace(' lo,hi=map(F,(baseLo,baseHi))',' reg_table.cache_clear();direct_height.cache_clear()\\n C0=origin_upper(x0)\\n lo,hi=map(F,(baseLo,baseHi))')\na=s.index(' lm=mass(la,lb);')\ns=s[:a]+\" lm=left_direct(la,lb); rm=mass(hi,F(1))\\n print('geometry exact',lo,hi,la,lb,'margins floors',(10**12*(lm-P-C0)).__floor__(),(10**12*(rm-P)).__floor__(),flush=True)\\n assert lm>P+C0,'cumulative mass'\\n rightOK=rm>P+C0\\n if not rightOK:\\n  left=[]\\n  rest=C0\\n  for a,b in cells(la,lb,5):\\n   w=left_direct(a,b,3); d=min(rest,w);rest-=d;w-=d\\n   if w:left.append((w,a-hi))\\n  assert rest==0\\n  right=[(w,a-hi) for a,b in cells(hi,F(1),8) if (w:=mass(a,b))>0]\\n  rightOK=mixed_exact(left+right,P)\\n  if not rightOK:\\n   # The origin has already been netted against certified later left masses.\\n   terms=left+right\\n   def lower(aa,bb):\\n    L=sum(w*exp_bd(q*(aa if q>=0 else bb))[0] for w,q in terms)\\n    U=sum(w*exp_bd(q*(bb if q>=0 else aa))[1] for w,q in pos)\\n    return L-U\\n   S=F(16)\\n   while S<=64 and sum(w*exp_bd(q*S)[0] for w,q in right if q>=0)<=P:S*=2\\n   if S<=64:\\n    Q=[(F(0),S,0)];marg=[]\\n    while Q:\\n     a,b,d=Q.pop();v=lower(a,b)\\n     if v>0:marg.append(v);continue\\n     if d==10:break\\n     m=(a+b)/2;Q.extend([(m,b,d+1),(a,m,d+1)])\\n    else:\\n     rightOK=True\\n     print('PHASE-TILTED MASS PASS',S,len(marg), (10**12*min(marg)).__floor__(),flush=True)\\n\\n assert rightOK,'positive half mass'\\n return True\\n\"\ns=s.replace(' np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)', ''' ss=F(D.subs({x:s.Rational((1+XBASE)/2),t:s.Rational((TL+TH)/2),bs:s.Rational((BL+BH)/2)}));assert ss,'center denominator'\n if ss<0:N,D=-N,-D\n np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)''')\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")"}
ROWS=[["low-joint","26/25","209/200","39/50","4/5","233/250","991/1000","21/25","179/200"],["low-joint","209/200","21/20","39/50","4/5","233/250","991/1000","21/25","179/200"],["low-joint","21/20","211/200","39/50","4/5","931/1000","991/1000","21/25","179/200"],["low-joint","211/200","53/50","39/50","4/5","463/500","991/1000","21/25","179/200"],["low-joint","53/50","213/200","39/50","79/100","459/500","989/1000","21/25","447/500"],["low-joint","213/200","107/100","39/50","79/100","459/500","989/1000","21/25","447/500"],["low-joint","53/50","213/200","79/100","4/5","917/1000","989/1000","21/25","447/500"],["low-joint","213/200","107/100","79/100","4/5","229/250","989/1000","21/25","447/500"],["low-joint","107/100","43/40","39/50","157/200","1811/2000","991/1000","21/25","179/200"],["low-joint","43/40","27/25","39/50","157/200","1811/2000","991/1000","21/25","179/200"],["low-joint","107/100","43/40","157/200","79/100","181/200","991/1000","21/25","179/200"],["low-joint","43/40","27/25","157/200","79/100","181/200","991/1000","21/25","179/200"],["low-joint","107/100","43/40","79/100","159/200","1809/2000","991/1000","21/25","179/200"],["low-joint","43/40","27/25","79/100","159/200","1809/2000","991/1000","21/25","179/200"],["low-joint","107/100","43/40","159/200","4/5","113/125","991/1000","21/25","179/200"],["low-joint","43/40","27/25","159/200","4/5","113/125","991/1000","21/25","179/200"],["low-joint","27/25","217/200","39/50","157/200","897/1000","991/1000","21/25","223/250"],["low-joint","217/200","109/100","39/50","157/200","1787/2000","991/1000","21/25","223/250"],["low-joint","27/25","217/200","157/200","79/100","1793/2000","991/1000","21/25","223/250"],["low-joint","217/200","109/100","157/200","79/100","357/400","991/1000","21/25","1783/2000"],["low-joint","27/25","217/200","79/100","159/200","112/125","991/1000","21/25","223/250"],["low-joint","217/200","109/100","79/100","159/200","891/1000","991/1000","21/25","89/100"],["low-joint","27/25","217/200","159/200","4/5","1791/2000","991/1000","21/25","223/250"],["low-joint","217/200","109/100","159/200","4/5","1779/2000","991/1000","21/25","1777/2000"],["low-joint","109/100","219/200","39/50","157/200","1773/2000","991/1000","21/25","1771/2000"],["low-joint","109/100","219/200","157/200","79/100","177/200","991/1000","21/25","221/250"],["low-joint","109/100","219/200","79/100","159/200","1767/2000","991/1000","21/25","353/400"],["low-joint","109/100","437/400","159/200","4/5","111/125","991/1000","21/25","887/1000"],["low-joint","437/400","219/200","159/200","4/5","221/250","991/1000","21/25","883/1000"],["low-joint","219/200","11/10","39/50","157/200","879/1000","991/1000","21/25","439/500"],["low-joint","219/200","439/400","157/200","79/100","1767/2000","991/1000","21/25","353/400"],["low-joint","439/400","11/10","157/200","79/100","22/25","991/1000","21/25","879/1000"],["low-joint","219/200","439/400","79/100","159/200","441/500","991/1000","21/25","881/1000"],["low-joint","439/400","11/10","79/100","159/200","439/500","991/1000","21/25","877/1000"],["low-joint","219/200","439/400","159/200","4/5","22/25","991/1000","21/25","879/1000"],["low-joint","439/400","11/10","159/200","4/5","219/250","991/1000","21/25","7/8"],["high0-joint","11/10","89/80","39/50","79/100","77/100","961/1000","551/1000","187/250"],["high0-joint","89/80","9/8","39/50","157/200","77/100","961/1000","551/1000","187/250"],["high0-joint","89/80","9/8","157/200","79/100","77/100","961/1000","551/1000","187/250"],["high0-joint","11/10","89/80","79/100","159/200","77/100","961/1000","551/1000","187/250"],["high0-joint","11/10","177/160","159/200","4/5","77/100","961/1000","551/1000","187/250"],["high0-joint","177/160","89/80","159/200","4/5","77/100","961/1000","551/1000","187/250"],["high0-joint","89/80","179/160","79/100","159/200","77/100","961/1000","551/1000","187/250"],["high0-joint","179/160","9/8","79/100","159/200","77/100","961/1000","551/1000","187/250"],["high0-joint","89/80","179/160","159/200","4/5","77/100","961/1000","551/1000","187/250"],["high0-joint","179/160","9/8","159/200","4/5","77/100","961/1000","551/1000","187/250"],["high1-tilt","9/8","23/20","39/50","79/100","753/1000","191/200","451/1000","93/125"],["high1-tilt","9/8","23/20","79/100","4/5","739/1000","191/200","451/1000","369/500"],["high2-regular","23/20","47/40","39/50","157/200","339/500","189/200","101/1000","57/100"],["high2-regular","23/20","47/40","157/200","79/100","333/500","189/200","101/1000","57/100"],["high2-regular","23/20","47/40","79/100","159/200","653/1000","189/200","101/1000","57/100"],["high2-regular","23/20","47/40","159/200","4/5","319/500","189/200","101/1000","57/100"],["high3-regular","47/40","19/16","39/50","157/200","82/125","469/500","101/1000","57/100"],["high3-regular","47/40","19/16","157/200","79/100","641/1000","469/500","101/1000","57/100"],["high3-regular","47/40","19/16","79/100","159/200","78/125","469/500","101/1000","57/100"],["high3-regular","47/40","19/16","159/200","4/5","151/250","469/500","101/1000","57/100"],["high4-convex","19/16","191/160","39/50","157/200","127/200","231/250","101/1000","57/100"],["high4-convex","19/16","191/160","157/200","79/100","123/200","231/250","101/1000","57/100"],["high4-convex","191/160","6/5","39/50","157/200","611/1000","231/250","101/1000","57/100"],["high4-convex","19/16","191/160","79/100","159/200","119/200","231/250","101/1000","57/100"],["high4-tilt","191/160","6/5","157/200","79/100","59/100","231/250","101/1000","57/100"],["high4-tilt","19/16","191/160","159/200","4/5","117/200","231/250","101/1000","57/100"],["high4-tilt","191/160","6/5","79/100","159/200","563/1000","231/250","101/1000","281/500"],["high4-tilt","191/160","6/5","159/200","4/5","66/125","231/250","101/1000","527/1000"]]
FIG={
 'low-joint':('ordinary_joint','.60','.83',7,'.0005'),
 'high0-joint':('ordinary_joint','.50','.60',7,'.001'),
 'high1-tilt':('ordinary_tilt','.45','.58',8,'.001'),
 'high2-regular':('regular_C0zero','.075','.50',9,'.001'),
 'high3-regular':('regular_C0zero','.075','.50',9,'.001'),
 'high4-convex':('regular_postC','.075','.50',9,'.001'),
 'high4-tilt':('regular_postC','.075','.50',9,'.001'),
}
required={ 'ordinary_joint':46, 'ordinary_tilt':2, 'regular_C0zero':8, 'regular_postC':8 }
assert len(ROWS)==64 and all(len(x)==9 for x in ROWS)
R=[tuple(map(F,r[1:5])) for r in ROWS]
assert len(R)==len(set(R))
xs=sorted({x for a,b,l,h in R for x in (a,b)});ts=sorted({t for a,b,l,h in R for t in (l,h)})
assert [xs[0],xs[-1],ts[0],ts[-1]]==list(map(F,['26/25','6/5','39/50','4/5']))
assert (len(xs)-1,len(ts)-1)==(23,4)
assert all(sum(a<=p<q<=b and l<=u<v<=h for a,b,l,h in R)==1 for p,q in zip(xs,xs[1:]) for u,v in zip(ts,ts[1:]))
assert Counter(FIG[r[0]][0] for r in ROWS)==required
driver="""
def replay(begin,stop):
 assert 0<=begin<stop<=len(ROWS)
 for index,(tag,a,b,l,h,lo,hi,la,lb,xbase,org,depth,step) in enumerate(ROWS[begin:stop],begin):
  print('FIXED',index,tag,a,b,l,h,flush=True)
  assert check(F(a),F(b),F(l),F(h),lo,hi,lb,la,xbase,org,depth,step,1)
  print('PASS FIXED',index,tag,a,b,l,h,flush=True)
 print('FINISHED FIXED',begin,stop,flush=True)
import sys
if len(sys.argv)==1:replay(0,len(ROWS))
else:
 assert len(sys.argv)==3
 replay(int(sys.argv[1]),int(sys.argv[2]))
"""
if not args.dry:
 assert args.output is not None
 args.output.mkdir(exist_ok=False)
for name,patch in PATCH.items():
 ns={'BASE':BASE,'MASS':MASS}
 exec(compile(patch,f'<{name} transform>','exec'),ns)
 checked=ns['s']
 rows=[r+list(FIG[r[0]][1:]) for r in ROWS if FIG[r[0]][0]==name]
 assert len(rows)==required[name]
 out=checked+'\nROWS='+repr(rows)+'\n'+driver
 compile(out,name+'.py','exec')
 digest=sha256(out.encode()).hexdigest()
 if not args.dry:(args.output/(name+'.py')).write_text(out)
 print(name,len(rows),digest,flush=True)
print('COVER exact 64 rows, 92 atoms; '+('compile-only' if args.dry else 'emitted four engines'),flush=True)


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
loT,hiT=map(F,{'74':('18/25','37/50'),'76':('37/50','19/25'),'80':('39/50','4/5')}[which])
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

## `stage.py`

```python
from pathlib import Path
import base64,gzip,json,sys
payload="ABzY8000000t4+@YjfK;mi;TN^aqhNBoUOThhwJJo{6iwsyma!&Qwye%Ebq0(V|G1q-@Ev{onUofRrfN$#l<$o!VLT!z6%<i;Ii<Iu!o##uugc=JZXJXA3RLy`YS<w9w+kGRsTtvg**hLc6?4B~e_8yv(v>OSH_ha21r*@WLx+^+=E{d=`O4md9RF5iCKF#C}cl5zT63<`vD6V&>V-;3ln__eGYnVpH6tx%cGKG##yum)|{3_|)j+!V7QxO(_c9xJkXD5L+HPW*D8BScmbQC`#RM-B!RyJnC_7M+1N4^MNz8hc@p=4iCnjWe<D4Zw*EckF0SJ40+^_I3ET+cN|aneco%`q+eW;sgq=0SjZ*N^}#Jx3;j~}{6bF+78+WV<=RS%Q|*g<6)a^THCM*lN=Qs{2aYxB-=v|4v<rQiB^&mfWbAnsvpJsgS!|r%q}sI`#z9H@(?W6QmaAnV^o6(9#U!5YvnL*E@tB&qm);4zXVBCabi`WrKCoQ&sT0-JBmwoFaD&w?n_5yFO`D62i!N)*Fx8M<fqSWgw_(!h%gO9v+pwn~GqE+(ltXO{>DXl(U505snDc7Lp0+`#W8>|)9Lgp0>j_qzy4RgMQR;YQmT?kb<X3kxt#-Dz1GC!093sonIgLVh)dqg;c*~_oL!D0TQAwH8c9urnXvm+F{DslI)MXQFnxxch5K~i<tA+I?R8$!3kp#Hzz>5|zR4tCQ<(W%MYF-*@5A@E}dqMB^R32F_%2l3fbkqxPN!G=Fr2%=AsXRy+-H>t1U~*?r8qT5DW22t&7Fu*c)z$e49>&{eIq0wfUNLm3+YYk_w9aqt<U(J)u)T&6lbR`JxL^hn!^Akc9$b#UPqR1?n$FuqfkW$^fjMUn=7Vwia3V>Td7PGd>-v}9-nST}VJ)I<G5X6|IILCT<yzn^ThLc4&GLnoXDc{HsI72RdC_7My{)$wopiMjxrf-&?Jhc@NV7$pQnOO{g2er8%A#ad%-rjIC2HIMEY-zFjN8fz-hZyV_OofGyMP4;R;<#U2Mrv<IFW<{r$I^GP;VO}Y%q{VrezCPSrv%yC7*kB`l6Ct=)W0;`TleFvxy^MJ;Nj=m?pP*x7Hys`oMl+S642#97t^8j6pK!(}*ZtYK=@O(T9dWACwI5UB@!@Y;nQ|=9dqq{uzE?nteE$C{KDe^<kp^;lzQn{X&CySAWrC+TE)w$)}1`@6YH6>oZ&;V2c*}%vxfNg*B1qq^$Z_)OocSotFOIBtgeU^VD{od#A@**`vrcF2*gUwLYF-UA4$fu(l?WLTIfoA3ndo`rEI6fB)Ck{^`D9Z;EV{2ZGywDy4lV@w}eTl3?+pO!gvMef*QT>f>RivczEE_bkT|R%DBTCG3btVGspg#QP$Q`aM4o{hk-veZTKmPH*h+(ReWKMML2@fk37TJveM5S$#Ap)g;=-?czi+sZMn2y4;o_NcAF;<wAB(xJ@?bAPAhh|4`{CzBf+E9D*v_+_ON&SUDB7!lGzRf8VZ?h*UqvuIRZ(g1%92*pth8Nur;39=&8m3WBUxF0G*Gi@-}D%ua7t@2s0NU9)uV?#p|VJ|_rc6yGe1+1A)#yHGc`*ql>z8nV7k0|=f&r55OF&f9ZqrySWQL*|h84Jo4xe~5mZ`fW~3&o1>5hkIIJqf)s~k*m->hB%6F8c5k?%t@sNJfqEJE=Mz1=t<V}1kBiT3=p2P3#kbtNsJhb-gTr%%8=A?lh&Sk{?4_eoEM}WXw;pYn`V4i5TtN+8PPF*@q_UY<5=Ja6hCQy%R@+-Z{Q{(isB#^X<2Aqgag)|UH$yz!dw|$aABI%L#X*1O)^b8VDRWp{A6-JH7RI%sAp6fjoH0nddVbiV<=1}X}hX)8Zz87l0w<v{Y%m2?nJUm!RmW7Kg$C!=cK|XcOnBf38Vkq?auL1R{*cD$hT|fuPDw{hb~2*nm_My`K6A7)t{(Fg!NHom+xdcKWSgmxKth(7t6#81f_T=5<a079tNT1nF!{EmPMe+1;X!z$kU<}5FyA?M9>0JuCuk_$`mKCRMwkfMT?e2S;ygdx_rCTW#&4VfP_Qjl%MeEvHo^SqYKlrJQTT$wB%VVwA{J13-t_*h9$%Kq)yxr(LbHvq)X48c-CviHCJj}hA_V$5m22_xTvB`)di4{J)uMOtn2FUb~jUsOH=2I6^vV1$URl3OK)=D&Zp)woTT&i{YgHh^mG5t%~k%fUf7Tn;?M%N3sm~N)M+IML{*_u0Mt0gu2ih8#`*rZZBiVP1tfU_^Jszdx_p$8gtiU~J#h(hct*1fZb~969n#7qpTfI9ZpsDGx}TEG{Uuv0kQbvE<|W863z%6~B~;|Pyo@PtGEJ<5WCd5h)5@6ud0rqhVux`QlTRbWdr{}RV9|^7r??O|sb9EBj1))p>?NDD>|WQlTCCL{cKh@kbe-0;VUH9q{Q@dcIl?cXN*Q~52<=AQ*XFWwz?|JoN+;f#FV*5PU*dyG4B}`sj)-dFGnaQ2r|Qj`o;7OZiWc#|8l)u94E;Z8*E7;z9zS|z{3zh?3ok}Kz>y#xYO6GksI0|tWyuPvmY$|T_12mDj5VRWdCKM?vQX29_`VN;D+O9eM!~AK0<*GXb>`+A(N({1*R9Yb|7hPUq}KT7z@jBRlXh*etL;3+#*k~f)%vDPj;1Nc;Hj!K43sThdz*x8ajSr;Bt*x4<tAs}BGRSqM6XRilQv*5O|OkZtA@y}<P?FxKxmudkY7dN>WFtNcRpCa1VyM<Q>hFg3p_A}Lmna|*Qp>8Sp?%<4?O@;lPXBUt#+76#rrFRFrD<o>`7`Ct~Zs_p4=qE;0c`@<p3FrAB|d*xteu|6_Dd84&_E0+S>ssS+b#AQ-0TCkX*qgFNvSwkCp#oRZ=`22Y{&duI%ZZOai)O5U0o?aPxxfw_+jCkrk_4w2bXJQ+0j{14fOk4w=HjEWVp*Qm!@xs|66=qbR;xu#f(O3id&t``qi<{%{!C{&+YX`<^q7#{FQ-`%!-^c+bP|I2v+0KqWsKhr|Aek37#7{Q+Rlzf!P|js^R%U_Tb@$AbM>upbNd|DA$;(6t>D>WI@Q&ZuO!xhmmp&Z{1$*LCR0tznldnxUG-F-!IwmZDk<vpJEDyCa(LM{xl^1O@|UJ4ayfp9BmJO%CO%vJ$N_69pD(gVZXERK2`{5Vdtyy}YJXwkmrov(>hCD|@#_tW{R5dX=?mQV_*cnYgyK@oM(Co~@?*X%JJ01Ze}*FHy_nlv~q1m#B%!F;rnu_fSN8;UU{WSoefCfb|~J25^!~l-r)hGKUzeX8nH?S&ja!$O;ikE5$a(SD<S2$3WGs@bY8>U{%AUO~D9L`~eX4BcxPp7RwExv0~c=RjRIZSuyxSFzyFXEn20)ULH#F)otLRhT1NgVf{7x#-7<Hx9C7BALM##t$ov;wNIqV+<Q`>?ayBqP(z2vF7k&1C$I*-Z*eXF@cIL*HylO1us<9+fU(?*2EH{OIHO_D9*&%`W%s#oqS4s$01AQZBziiyI8ZI7ZZ;I1k6E(mkQQ#`ul+S_3)jYJ(fRC=7U{>y`f>pV>L2qZ^WT|XsRiX}MgbN)KYiNmGR;ba^QTT++&+sulU|DqLtP4q>EDp+dN=8RZI!Nn$Wmb_j8q~O6p<b(j3mpH8V@O`(|J%p2XN>?{tOAj|7R$uD(9;o)>-`G>Ox2<hbU$3`ATI;1k<-mAED#>qv7{ZQCOA#<ziXamJ-OIwv<3->DS<*lJNc|e2KSJ<tvOY4sIyyMrECMQC~!mNCr}%;@f8J*FX$~w;0tgsf8-v@D-RP*KS-NxL|VgA)%VxzdvbL0@WfSp?0&fdVXIkR{qjUQ9EN|xI&zvx^X$%6fpuY0$PCqI26)$IrDJ5p)4*v`QfLnObA6MSX79ngr$`7q5;4=G7hV*D%_+Zgm1YMYWFP#aPXp@JzG8PQS}^<BL7*Hirt`=Kp%;uewU6@@vuVBE@M$h714Iecp=(Udyv)veBlLNvMJ+0gR{qoOrp~$|M<YB&nWbh_&X{FdpmFH4@`noBl=z4Ig{whvKo1l_tB4eTPi+kQV|j?q-~I7VZy@MUL7hmq@1j9bvZ7xRhXPrN>U()hVcIhhPyTqkuet%DDLU}^~nvY!C027Tl&gq59{Ml2_?tY7F+YZ(GsI_XSG?&<R|H5nFv$pJH}fXI4<?^SgzSn8VTe8rgrlaywSyn0p6iSG@Ze)ZuV$YO_d)iu&Z%ZY&RHT`e-|Q+;?c-_3VM&8`kaqOKx1AdczQUoDD3x0b;YUVb;r`-B)cj0W+OGulH0Pv0g#=ovH61Ow$Bd<ucNjX*%h89b4|O+tvG~I^IRLfZ^V%OCPS3O%`mL`ijQe;DbL2UC&9_!%SY;NemOb=_(K&C`!~<F)Ss!5YOd8w{iMNXT*kx(6e1JW1T%DXAiS8E|UiDD#~{*M0@A<ogJZ0CT^2rxYRxfNZY;YU7f{N*$opo+uPNy8uP^+8CV^JWJOmMW_ubtD8ic8<d&45*e=c8$~szQ6-sRCvkYq2P?@%$tz8|Vo~k!!YWpJ9i>Fkox@Ys%O_v=?riHFnOHcUj>JZ&GV_~^j3ODobv4)(ZKB=g*M_YVEwv=-oRRn+P$nSDRC1I^uIZb{e+-Covo*?tTUfs=mbOTco%T_fTi@5S07G$1a?o=k`N26xvt>c2}x=QUVHTEmz=Xj|@D{OaxZdc`=$$Ma$cFpFNTh$0DYZNSGZjC1R8%+*#OKnQ&a*;g>l10Zm3SfYWFe|Cy<+-=fulLo-zA|r(L;{PVNjM}+y-0=%Hn?-Ep~bHq)Oujxe&@J|G{|y_PLyfC0v9p-cgjwuohb3Jr261Pbm1CQ>N227p9LXh7)O!*Rm$L6MstR#!zHUIET^alOtC@o+El#wtGxJ+c<}>XRo16%FybZS530yUV?%^Q08|e{!s=TmAOadqfg&)53UiY-NBhh%8ZbvOaa|&pUzh)qrD3ejTJ!RtKo-{4OuGZ_Nwsh8+I&3K-cNXY{omiF+L=qY2EWlAx)b}G(UBa^OGF|HD>7j>kQX3T``h+QD}@WK^x}lRqMQ-5wmN%(i1%2}GE8pqZ4MrvY*R4SRG&oKyRNe;HZ}G~S)ca|b1yvAF^nb*wlk<eLaJV;W+M%pKz#?3<u_ytx^08jIH_8jHYklMmyj@~3bMOUSfRU5w+bV-m<&X$rH<gX0;JWcwn&=W>hlV{vwHplSSU_w!nPcH6~QWkcSNugLgCY*%mGo5i5{ukT4qHoKWsh4Whzi50`4VLS5`kC1R_Ze!0H}1iC1fEONNFjHlgY>&sKLcZ74sq?0+6AI=5mSm(t>Qz?T+1;@%_fJ>uRY?mgn(Bkn!o-hT(~J)+qonmwY~Bbq&;*&~|$e~4!5-)_~M15jK1aa8;J{{U(BIy<F3000"
templates=json.loads(gzip.decompress(base64.b85decode(payload)))
mode=sys.argv[1]; assert mode in ('74','76','80')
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
 l,m,h='F(39,50)','F(79,100)','F(4,5)'
 k0,k1,D,Q,cap='F(39,89)','F(4,9)','F(5,801)','F(34,39)','F(88,100)'
 level=256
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
s=patch(s,'klo=F(33,83);','klo=F(39,89);' if mode=='80' else 'klo=F(3,8);')
if mode=='80':
 s=patch(s,'  om=sum(', '  aa=243*F(comb(242,121),4**121)**2;assert aa<F(16,25)\n  om=sum(')
 s=patch(s,'*F(2,3)*beta**121','*aa*beta**121')
s=patch(s,'assert E<1',f'assert E<{level}')
s=patch(s,"'PASS' if E<1",f"'PASS source-error<{level}' if E<{level}")
emit('beta',s)
print('COMPLETE RECONSTRUCTED SOURCE CHECKERS',mode)



```

## `witness.py`

```python
from fractions import Fraction as F
from itertools import product
from math import comb,factorial
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
import sys,json
p=Path(sys.argv[1]).read_bytes()
assert sha256(p).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(p);UN=sum(F(abs(v),d) for u in U for _,v,d in u);assert UN==65084
R=int(sys.argv[2]);N,M,D=52,300,16;q0=F(407,500);qmax=F(84,100)
nmax=max(ix for u in U for (ix,iz,ik),v,d in u)
mu=[F(comb(2*j,j),4**j) for j in range(M+nmax+N+1)]
alpha=[(2*m+1)*mu[m] for m in range(M+1)]
@lru_cache(None)
def a(j,ix,m):
 return R**j*alpha[m]*sum(F(R**n,factorial(n)*(n+j+1))*mu[ix+m+n] for n in range(N+1))
@lru_cache(None)
def b(j,ix,d):
 return sum(a(j,ix,m)*comb(m,d)*q0**(m-d) for m in range(d,M+1))
P={}
for j,u in enumerate(U):
 for (ix,iz,ik),v,d in u:
  for n in range(D+1):
   key=(iz,ik,n);P[key]=P.get(key,0)+F(v,d)*b(j,ix,n)
A=UN*max(1,abs(R)**3)
tailq=qmax**(M+1)*(F(2*M+3,1)/(1-qmax)+2*qmax/(1-qmax)**2)
taile=F(abs(R)**(N+1),factorial(N+1))/(1-qmax)**2
def qrem(rad):
 qq=q0+rad; n=D+1
 acc=sum(alpha[m]*comb(m,n)*qq**(m-n) for m in range(n,M+1))
 return acc*rad**n
def bern(a,b,l,h):
 z0,z1=1/b,1/a; k0,k1=l/(1+l),h/(1+h)
 ql,qh=(1+z0)*k0,(1+z1)*k1
 assert F(0)<ql<=qh<qmax
 L=[z0,k0,ql-q0]; H=[z1,k1,qh-q0]; DEG=(5,5,D)
 J=P
 for i,deg in enumerate(DEG):
  CQ=[[sum(F(comb(k,c)*comb(row,c),comb(deg,c))*L[i]**(k-c)*(H[i]-L[i])**c for c in range(min(k,row)+1)) for k in range(deg+1)] for row in range(deg+1)]
  J={key:sum(J.get(key[:i]+(k,)+key[i+1:],0)*CQ[key[i]][k] for k in range(deg+1)) for key in product(*(range(d+1) for d in DEG))}
 rad=max(abs(ql-q0),abs(qh-q0));err=A*(tailq+taile+(1+taile)*qrem(rad))
 return min(J.values())-err,max(J.values())+err,err
def show(alls):
 a,b,l,h=map(F,alls);lo,hi,e=bern(a,b,l,h)
 print('signed floor/upper 1e12',R,a,b,l,h, (10**12*lo).__floor__(),(10**12*hi).__ceil__(),'error ceil',(10**12*e).__ceil__(),flush=True)
 return hi<0
checks=[['1.2','1.2','.81','.81'],['1.175','1.2','.78','.8'],['1.19','1.2','.78','.8'],['1.2','1.2','.78','.8'],['1.175','1.2','.8','.815']]
assert show(checks[0])
assert show(checks[1])
assert show(checks[2])
assert show(checks[3])
show(checks[4])


```

