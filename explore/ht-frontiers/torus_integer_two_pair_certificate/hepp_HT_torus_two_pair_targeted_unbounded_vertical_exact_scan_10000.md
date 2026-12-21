# Exact two-pair candidate search with first-coordinate bound 10,000 and no vertical-coordinate bound

Together with the earlier exact extreme-aspect theorem, this proves an unbounded statement: any open two-pair shortest shell in the fixed-source torus graph for which (min(|x|,|X|)≤1045) keeps its first action, regardless of the other reciprocal vector coordinates (resonant cases are independently covered). Within the search itself, all fully nonresonant pairs with (max(|x|,|X|)≤10000) are covered; no bound at all is placed on y or Y.

## Exact geometric pruning and complete arithmetic enumeration

Choose canonical independent orientations 0<x<X with **both determinant signs**, δ=±1. Equal first coordinates were already excluded by the exact half-integer shear argument. Unimodularity imposes coprime x,X. For each ordered first-coordinate pair and determinant sign choose y₀ in [0,x) via X y₀≡−δ (mod x), and set Y₀=(δ+X y₀)/x. All solutions are (y=y₀+w x, Y=Y₀+w X) with w any integer. Thus this enumeration has no vertical-coordinate truncation.

Write (S=x²+X²), (D=X²−x²), (B_4=x⁴+X⁴), (P=xX). At any physical simultaneous zero the previous geometric theorem gives (0<|t|<t_b), (t_b=min(1/2,7/D)), and c(t)=c_*(t), its exact critical shear. We know (|c'(t)|≤4D/S²) and (|c_*'(t)|≤1/3) for |t|≤1/2. The latter follows directly from (ε=z⁴(1-t²)²/[144(1-z²/2)(1-zt)²]): (z⁴/(1-z²/2)≤2) and the derivative of the second factor is bounded by 24. Hence
`|c(0)-c_*(0)|≤t_b(1/3+4D/S²).`
This tolerance is at most 5/12<1/2, because (D/S²≤1/(8x²)) by ((X²-3x²)²≥0). Thus at most one integer w is allowed. The exact common denominator of the difference at zero can be taken (D_0=72B_4S²); its numerator for w=0 is
`N_0=72B_4 S(x y₀+X Y₀)+45B_4S²+8P⁴.`
Choose the nearest integer (w=-lfloor(N_0+D_0/2)/D_0floor). If (t_b=a_b/b_b) take this representative only when
`|N₀+w D₀| b_b ≤24 B₄ a_b (S²+12D)`.
All pruning is integer exact. For each survivor, reconstruct both complete signed F,G polynomials and compute an exact rational gcd and real-root count in [−1/2,1/2]. This is an exact exhaustive certificate in the stated first-coordinate region, not merely a numerical search for near roots.

## Results and unbounded corollary

At max first coordinate 10,000 the enumeration tests 60,794,970 determinant-oriented coprime first-coordinate pairs; only 335 integer representatives satisfy the necessary geometry. Eight are resonant (separately protected). Of the 327 fully nonresonant survivors, 322 have unit gcd, four have gcd t−1 and one has gcd t+1. No physical cosine belongs to these gcds. As a smaller replication point, at max 3000 the corresponding totals are 5,472,374 determinant-oriented pairs, eight resonant, 117 nonresonant survivors: 112 unit gcd, four t−1 and one t+1.

If the smaller positive first coordinate x is at most 1045 but X>10000, then (X⁴>10000⁴≥8·1045⁵) and (X≥40). The exact independent extreme-aspect theorem then excludes a simultaneous zero. This proves the unbounded min-coordinate closure stated above. Treat a zero first coordinate as the separately proved vertical-resonant case. No assertion about all integer pairs beyond these bounds is made.

## Standalone replay

Save as replay.py and run `python replay.py 10000` (or 3000 for quicker replication). Uses only exact Python integers, SymPy rational interpolation, gcd, Sturm real-root count.

```python
from itertools import product
import sympy as S
import sys,time
A,B,dx,dy,m,t=S.symbols('A B dx dy m t')
P=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=S.Poly(P,A,B,dx,dy,m).terms()
terms=[(i,j,x,e,int(c),2-(i+j-(1-x))//2) for (i,j,x,y,e),c in terms]
assert min(5-i-j-e for i,j,x,e,c,r in terms)>=0
def mode(n,j,N,J,t):
 d=n-j; DK=n*J-j*N; h=1-t*t; a=N-t*n;b=J-t*j
 ap=[a**i for i in range(6)];bp=[b**i for i in range(6)];hp=[1,h,h*h]
 F=(15*j*a**3-(6*j+15*n)*a*a*b+(-9*j+6*n)*a*b*b+9*n*b**3)+h*(a*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+b*(33*j*j*n-42*j*n*n+9*n**3))
 G=sum(c*ap[i]*bp[k]*d**e*j**(5-i-k-e)*hp[r]*(a if x else -n) for i,k,x,e,c,r in terms)
 return -F*DK,-G*DK,d
# each per-mode cleared denominator factors 2/(27*d²) for F, 1/(108*d⁴) for G
# compare at common denominators and use s=1−t² to clear the full rational polynomials
def values(x,y,X,Y,t):
 f,g,d=mode(x+y,y,X+Y,Y,t);F,G,D=mode(X+Y,Y,x+y,y,t)
 return f*D**2+F*d**2,g*D**4+G*d**4
def interp_data(k):
 pol=[S.Poly(S.prod(t-j for j in range(k+1) if j!=i)/S.prod(i-j for j in range(k+1) if j!=i),t) for i in range(k+1)]
 return [[p.nth(d) for p in pol] for d in range(k+1)]
data3,data5=interp_data(3),interp_data(5)
def exact(v,d):return S.Poly(sum(sum(a*b for a,b in zip(row,v))*t**i for i,row in enumerate(d)),t)
def moddata(data,p):return [[int(a.p)*pow(int(a.q),-1,p)%p for a in row] for row in data]
primes=[10007,10009];mat=[(moddata(data3,p),moddata(data5,p)) for p in primes]
def degree(v):
 w=v
 while v:
  if len(set(v))==1:return len(w)-len(v) if any(v) else len(w)-len(v)-1
  v=[b-a for a,b in zip(v,v[1:])]
 return -1
def alg(p,r,mats):
 out=[]
 for v,M in zip(r,mats):
  q=[sum(a*(b%p) for a,b in zip(row,v))%p for row in M]
  while q and not q[-1]:q.pop()
  if len(q)-1!=degree(v):return True
  out.append(q)
 f,g=out
 if not f or not g:return True
 while g:
  inv=pow(g[-1],-1,p)
  while len(f)>=len(g):
   k=len(f)-len(g); c=f[-1]*inv%p
   for i,a in enumerate(g):f[i+k]=(f[i+k]-c*a)%p
   while f and not f[-1]:f.pop()
  f,g=g,f
 return len(f)>1
# bounded generation from determinant equation xY-yX=±1.
def oriented(x,y):return x>0 or (x==0 and y>0)
def seamlist(BD):
 import math
 for x in range(1,BD+1):
  for y in range(-BD,BD+1):
   if math.gcd(x,y)!=1 or y==0:continue
   for sign in [-1,1]:
    X0=(-sign*pow(y,-1,x))%x if x>1 else 0
    for X in range(X0 if X0 else x,BD+1,x):
     Y=(sign+y*X)//x
     if abs(Y)<=BD and (x,y)<(X,Y):yield x,y,X,Y
def exceptional(x,y):return not y or not x+y or x+y in [y,-y]

from math import gcd
from collections import Counter
limit=int(sys.argv[1]); tot=0;possible=[]; skip=Counter()
for x in range(1,limit):
 for X in range(x+1,limit+1):
  if gcd(x,X)!=1:continue
  tot+=2
  inv=pow(X,-1,x)
  sh=x*x+X*X; Diff=X*X-x*x; A4=x**4+X**4; P=x*X
  da,db=(1,2) if Diff<=14 else (7,Diff)
  den=72*A4*sh*sh; offset=45*A4*sh*sh+8*P**4
  upper=24*A4*da*(sh*sh+12*Diff)
  for det in [-1,1]:
   y0=((-det)*inv)%x;Y0=(det+X*y0)//x
   N=72*A4*sh*(x*y0+X*Y0)+offset
   w=-((N+den//2)//den)
   if abs(N+w*den)*db>upper:continue
   y,Y=y0+w*x,Y0+w*X
   if exceptional(x,y) or exceptional(X,Y):skip['resonant']+=1;continue
   possible.append((x,y,X,Y,det))
 if limit>=1000 and x%500==0:print('progress',x,len(possible),flush=True)
print('pairs',tot,'targeted possible',len(possible),skip,flush=True)
C=Counter()
for x,y,X,Y,det in possible:
 f,g=zip(*(values(x,y,X,Y,u) for u in range(6)))
 F,G=exact(f[:4],data3),exact(g,data5)
 Z=S.gcd(F,G)
 C[str(Z.monic().as_expr()) if not Z.is_zero else 'zero']+=1
 assert not Z.is_zero and Z.count_roots(-S.Rational(1,2),S.Rational(1,2))==0,(x,y,X,Y,Z)
print('gcd census',C,flush=True)

if limit==10000:
 assert tot==60794970 and len(possible)==327 and skip==Counter({'resonant':8})
 assert C==Counter({'1':322,'t - 1':4,'t + 1':1})
if limit==3000:
 assert tot==5472374 and len(possible)==117 and skip==Counter({'resonant':8})
 assert C==Counter({'1':112,'t - 1':4,'t + 1':1})
```
