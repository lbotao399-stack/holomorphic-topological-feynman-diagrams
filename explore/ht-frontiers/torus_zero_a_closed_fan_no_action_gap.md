# Every shortest tied shell containing the zero-a-label reciprocal pair is protected

Use k=(−1,1), whose two fixed projected source labels are (0,1). By unimodularity, orienting its independent shortest partner so that det(k,l)=−1 gives precisely l=(m+1,−m), m∈Z. At any open two-pair tie every actual first action is the shortest geometric action. Both closed triple endpoint families are protected as well. This statement uses the exact known vertical and opposite-label cases when those are also present.

Normalize their common reciprocal length to 1, write t for the normalized cosine and h=1−t². The active b_source has transverse coordinate A=(−m−t)/√h while the zero-a transverse coordinate is B=1/√h. Its S₂ and S₃ are the previously independently replayed zero-a formulas:
```
(2/27)(19−9A²−6AB+15B²),
−(−216A⁴+288A³B+432A²B²−297A²−864AB³+378AB+360B⁴−81B²−469)/108.
```
The second constituent has labels (1,−m), treated by the homogeneous distinct-phase formula except m=0 (use actual horizontal), m=−1 (vertical), m=1 (opposite labels). Vertical m=−1 and opposite m=1 inherit their already proved complete-shell results. Otherwise the actual summed second coefficient is
`−2P/[27(m+1)²(t²−1)]`, with
```
P=−9m⁴+52m³t³−70m³t−12m³+52m²t³−4m²t²−82m²t+4m²
  −52mt³−8mt²+28mt+32m−52t³−4t²+64t+16.
```
For m≥4, derivative is convex with both endpoint values negative; P(−1/2)<0. For m≤−4, derivative is concave with both endpoint values positive; P(1/2)<0. These all follow from signed coefficients after m=4+u or m=−4−u, u≥0. Thus S₂ is nonzero on every such open seam. In fact it is negative. The five unchecked m are −3,−2,0,2,3: each has exactly one simple S₂ zero, and the respective strict S₃ signs there are +,+,−,+,+. Exact rational gcd and isolating-interval Sturm prove this, including the actual horizontal third coefficient at m=0. There is no inference from finite numerical convergence.

Generic triple endpoint full S₂ is respectively
```
t=−1/2:
−4(6m⁶+2m⁵−7m⁴−28m³−23m²−14m−2)/[27m²(m+1)²],
t=+1/2:
−4(6m⁶+38m⁵+93m⁴+84m³−39m²−126m−66)/[27(m+1)²(m+2)²].
```
They each have numerator with no rational root. These come from adding k+l at the negative endpoint, or l−k at the positive endpoint; each third representative has cosine +1/2 with l. The use of distinct labels for that third pair requires exclusion of any additional zero or repeated label. At t=−1/2, m=0,−1 give a vertical pair, and m=1,2 contain the opposite-label pair (m=1 already in the initial pair list); at t=+1/2, m=−2,−1 give a vertical pair, and m=0,1 contain the opposite-label pair. Every exception thus already belongs to a proved protected full-shell class. The formal endpoint formulas are not applied on those exceptional inputs.

This result fills the entire zero-a-label family. It does not prove the remaining distinct-label cases outside bounded scan/fan results, or arbitrary flat reconstruction. All signs concern the prescribed real physical-minus-median correction.

## Exact standalone replay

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


def horizontal(Q):
 c=Q[0,1]/Q[0,0];b=Q[1,1]/Q[0,0]
 f=2*((24*c-61)*b*b+(76*c*c-52*c)*b+52*c**3)/(27*b*(b-c*c))
 g=-(216*b**3*c+1307*b**3+360*b*b*c**3-2119*b*b*c*c+780*b*b*c+1172*b*c**4-1560*b*c**3+780*c**5)/(108*b*(b-c*c)**2)
 return S.factor(f),S.factor(g)
def zero(A,B):
 f=S.Rational(2,27)*(19-9*A*A-6*A*B+15*B*B)
 g=-(-216*A**4+288*A**3*B+432*A*A*B*B-297*A*A-864*A*B**3+378*A*B+360*B**4-81*B*B-469)/108
 return [S.factor(S.factor(v).subs(z*z,1-t*t)) for v in [f,g]]

m,z=S.symbols('m z')
P2=-9*m**4+52*m**3*t**3-70*m**3*t-12*m**3+52*m*m*t**3-4*m*m*t*t-82*m*m*t+4*m*m-52*m*t**3-8*m*t*t+28*m*t+32*m-52*t**3-4*t*t+64*t+16
def q(m,T): 
 K=S.Matrix([[-1,m+1],[1,-m]])
 return K*S.Matrix([[1,T],[T,1]]).inv()*K.T
O2,O3=zero((-m-t)/z,1/z)
for r in [-3,-2,0,2,3]:
 if r==0:Dist3=horizontal(q(r,t))[1]
 else:
  v=[mode(1,-r,0,1,u)[1] for u in range(6)]
  Dist3=exact(v,data5).as_expr()/(108*(r+1)**4*(1-t*t)**2)
 G=S.factor(O3.subs(m,r)+Dist3); N=S.fraction(G)[0]
 H=S.Poly(P2.subs(m,r),t)
 gg=S.gcd(H,S.Poly(N,t))
 bracket=[(l,h) for (l,h),i in H.intervals(eps=S.Rational(1,1000)) if l>=-S.Rational(1,2) and h<=S.Rational(1,2)]
 data=[(l,h,S.Poly(N,t).count_roots(l,h),S.sign(G.subs(t,l))) for l,h in bracket]
 assert gg.degree()==0 and len(data)==1 and data[0][2:]==(0,-1 if r==0 else 1)
 assert H.count_roots(-S.Rational(1,2),S.Rational(1,2))==1
 print(r,gg.degree(),data)
for sg in [-1,1]:
 T=S.Rational(sg,2)
 nc,jc=1,-m-sg
 F=2*mode(nc,jc,1,-m,S.Rational(1,2))[0]/(27*(nc-jc)**2*S.Rational(3,4))
 # valid det sign is +1 when sg = -1 and -1 otherwise (mode's use DK assumes ±1)
 total=S.factor(-2*P2.subs(t,T)/(27*(m+1)**2*(T*T-1))+F)
 assert not S.Poly(S.fraction(total)[0],m).ground_roots()
 print('generic triple',sg,S.factor(F),total,'rational roots',S.Poly(S.fraction(total)[0],m).ground_roots())

u=S.symbols('u')
def strict(expr,sgn):
 assert all(sgn*d>0 for d in S.Poly(S.expand(expr),u).all_coeffs())
for T in [-S.Rational(1,2),S.Rational(1,2)]:
 strict(S.diff(P2,t).subs({m:4+u,t:T}),-1)
 strict(S.diff(P2,t).subs({m:-4-u,t:T}),1)
strict(P2.subs({m:4+u,t:-S.Rational(1,2)}),-1)
strict(P2.subs({m:-4-u,t:S.Rational(1,2)}),-1)
assert S.cancel(O2.subs(m,0)+horizontal(q(0,t))[0]+2*P2.subs(m,0)/(27*(t*t-1)))==0
```

Dependencies: [vertical](torus_vertical_shortest_shells_no_action_gap.md) and [opposite labels](torus_opposite_label_closed_fan_no_action_gap.md). The exact standalone replay reproduced the stated signs and finite exceptional cases.
