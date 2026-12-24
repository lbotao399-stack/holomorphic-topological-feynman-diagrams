# Every shortest tied shell containing the opposite-label reciprocal pair is protected

Take fixed original source labels a=(1,1), b_source=(0,1), and the exceptional primitive pair represented by k=(−2,1), so the projected labels are (−1,1). Every unoriented independent shortest partner can be oriented to determinant −1 with k (shortest pairs are unimodular). In that orientation it is exactly l=(2m+1,−m), m∈Z. Let t∈(−1/2,1/2) be their normalized cosine, with common reciprocal length λ. Then the actual minimal physical action 2πλ always survives. The full signed second relative prefactor has one simple zero exactly in the 15 seams m=−9,…,5. At each zero the full third is nonzero: strictly negative except m=−1, where it is positive. For all other m the second prefactor is strictly positive on the open seam. The two triple-endpoint families are also protected after adding the third mode. No claim about other resonant families or global flat reconstruction is made.

## Exact expressions and signs

With common shortest length scaled to one, write h=1−t² and use the opposite-label aligned source transverse coordinates A=−(m+1+t)/√h, B=(−m−t)/√h. Only the a source is aligned by sign; retain its original multiplier sign. The already verified opposite-label second and third terms are
```
S₂(opp)=(5A²+2AB−3B²−28)/18,
S₃(opp)=−(90A⁴+216A³B+108A²B²+207A²−72AB³+198AB−54B⁴−9B²+1676)/432.
```
The full third expression follows from the weighted repeated-node phase integrals staged in the unique-shortest audit; opposite m1 pieces have exact canceling π² and π⁴ at this jet, with m2 +8/27. One must not substitute coincident labels into the distinct-node phase expression. The companion l has distinct labels (m+1,−m) except m=0 (horizontal) and m=−1 (zero-a), for which use their actual dedicated exact formulas. The combined coefficient for **all** m is
`S₂=P/[54(2m+1)²(t²−1)]`, with
```
P=−48m⁴+832m³t³−928m³t−192m³
  +1664m²t³+64m²t²−1904m²t−376m²
  +1040mt³+64mt²−1304mt−352m+208t³+16t²−388t−151.
```
For m≥1 the derivative is convex and negative at both endpoints, certified symbolically by the shifted coefficient check below. For m≤−2 the derivative is concave and positive at both endpoints by the analogous check. For m≥6, P(−1/2)<0 by the shifted polynomial sign; for m≤−10, P(1/2)<0 analogously. Thus away from the fifteen seams there is no leading-prefactor zero, with the prefactor positive. The 15 remaining cases are exactly isolated by rational Sturm intervals (all cases have a single simple root); the summed S₃ numerator is coprime to P, and its strict sign follows by the absence of any roots in each isolated interval and exact endpoint evaluation. Neither a floating-point near-root test nor a bounded scan over the infinite family is used.

At t=−1/2 add k+l. At t=+1/2 add l−k. The exact complete relative second coefficients are respectively
```
2(32m⁵+48m⁴+96m³+48m²+6m+33)/[27(2m−1)²(2m+1)],
2(32m⁵+208m⁴+608m³+944m²+742m+263)/[27(2m+1)²(2m+3)].
```
Each numerator has no rational root (exact factor check); denominators never vanish for integer m. At m∈{−2,−1,0,1} where a companion or third pair hits a zero label, direct dedicated frame calculations give the same specialized values, checked separately in the replay. The third pair is never vertical: its first coordinate is 2m−1 or 2m+3. Hence all three terms are in the same relative S₂ order, not a cancellation against a potentially lower vertical power.

On a compact subsegment about a simple S₂ root, the exact real equality curve shifts by −ρ S₃/(2πλ S₂′)+O(ρ²), while the first action remains the same at the fixed limiting Gram. This is a fixed-shell real-lateral-average assertion, not a statement that a lateral imaginary jump agrees with the real exact correction.

## Executable exact replay

The following standalone expression-based replay uses rational coefficient interpolation from the audited homogeneous Watson polynomial. The initial helper functions shared with the general seam verifier are included; only the finite root branches invoke exact rational isolation.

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

m,z=S.symbols('m z')
a=-(m+1+t)/z;b=(-m-t)/z
Opp3=-(90*a**4+216*a**3*b+108*a*a*b*b+207*a*a-72*a*b**3+198*a*b-54*b**4-9*b*b+1676)/432
Opp3=S.factor(S.factor(Opp3).subs(z*z,1-t*t))
P2=-48*m**4+832*m**3*t**3-928*m**3*t-192*m**3+1664*m*m*t**3+64*m*m*t*t-1904*m*m*t-376*m*m+1040*m*t**3+64*m*t*t-1304*m*t-352*m+208*t**3+16*t*t-388*t-151
root_cases=[]
for r in list(range(1,6))+list(range(-9,-1)):
 v=[mode(r+1,-r,-1,1,u)[1] for u in range(6)]
 Dist3=exact(v,data5).as_expr()/(108*(2*r+1)**4*(1-t*t)**2)
 G=S.factor(Opp3.subs(m,r)+Dist3); N=S.fraction(G)[0]; D=S.fraction(G)[1]
 H=S.Poly(P2.subs(m,r),t)
 gg=S.gcd(H,S.Poly(N,t))
 bracket=[(l,h) for (l,h),i in H.intervals(eps=S.Rational(1,1000)) if l>=-S.Rational(1,2) and h<=S.Rational(1,2)]
 data=[(l,h,S.Poly(N,t).count_roots(l,h),S.sign(G.subs(t,l))) for l,h in bracket]
 assert gg.degree()==0 and len(data)==1 and data[0][2:]==(0,-1)
 print(r,gg.degree(),data)

def horizontal(Q):
 c=Q[0,1]/Q[0,0];b=Q[1,1]/Q[0,0]
 f=2*((24*c-61)*b*b+(76*c*c-52*c)*b+52*c**3)/(27*b*(b-c*c))
 g=-(216*b**3*c+1307*b**3+360*b*b*c**3-2119*b*b*c*c+780*b*b*c+1172*b*c**4-1560*b*c**3+780*c**5)/(108*b*(b-c*c)**2)
 return S.factor(f),S.factor(g)
def zero(A,B):
 f=S.Rational(2,27)*(19-9*A*A-6*A*B+15*B*B)
 g=-(-216*A**4+288*A**3*B+432*A*A*B*B-297*A*A-864*A*B**3+378*A*B+360*B**4-81*B*B-469)/108
 return [S.factor(S.factor(v).subs(z*z,1-t*t)) for v in [f,g]]
def q(m,T): 
 K=S.Matrix([[-2,2*m+1],[1,-m]])
 return K*S.Matrix([[1,T],[T,1]]).inv()*K.T
others={0:horizontal(q(0,t)), -1:zero((1-t)/z,-1/z)}
for r in [0,-1]:
 G=S.factor(Opp3.subs(m,r)+others[r][1]); N=S.fraction(G)[0]
 H=S.Poly(P2.subs(m,r),t)
 gg=S.gcd(H,S.Poly(N,t))
 bracket=[(l,h) for (l,h),i in H.intervals(eps=S.Rational(1,1000)) if l>=-S.Rational(1,2) and h<=S.Rational(1,2)]
 data=[(l,h,S.Poly(N,t).count_roots(l,h),S.sign(G.subs(t,l))) for l,h in bracket]
 assert gg.degree()==0 and len(data)==1 and data[0][2:]==(0,-1 if r==0 else 1)
 assert H.count_roots(-S.Rational(1,2),S.Rational(1,2))==1
 assert S.cancel(P2.subs(m,r)/(54*(2*r+1)**2*(t*t-1)) - ((5*a*a+2*a*b-3*b*b-28)/18).subs(m,r).subs(z*z,1-t*t)-others[r][0])==0
 print(r,gg.degree(),data)
u=S.symbols('u')
def signed_coeff(expr,sign):
 return all(sign*c>0 for c in S.Poly(S.expand(expr),u).all_coeffs())
for sg in (-1,1):
 T=S.Rational(sg,2)
 assert signed_coeff(S.diff(P2,t).subs({m:1+u,t:T}),-1)
 assert signed_coeff(S.diff(P2,t).subs({m:-2-u,t:T}),1)
assert signed_coeff(P2.subs({m:6+u,t:-S.Rational(1,2)}),-1)
assert signed_coeff(P2.subs({m:-10-u,t:S.Rational(1,2)}),-1)
Rminus=32*m**5+48*m**4+96*m**3+48*m*m+6*m+33
Rplus=32*m**5+208*m**4+608*m**3+944*m*m+742*m+263
assert not S.Poly(Rminus,m).ground_roots()
assert not S.Poly(Rplus,m).ground_roots()
for r,sg in [(1,-1),(-2,1),(0,-1),(-1,1),(0,1),(-1,-1)]:
 T=S.Rational(sg,2)
 nc,jc=(r,1-r) if sg==-1 else (r+2,-r-1)
 if (nc,jc)==(1,0):F=horizontal(q(r,T))[0]
 elif (nc,jc)==(0,1):F=zero((2*(-r)-1)/S.sqrt(3),2*(r+1)/S.sqrt(3))[0]
 else:
  # v=(r+1,-r) has cosine +1/2 with the third representative for sg=−1 or +1.
  F=2*mode(nc,jc,r+1,-r,S.Rational(1,2))[0]/(27*(nc-jc)**2*S.Rational(3,4))
 total=S.factor(P2.subs({m:r,t:T})/(54*(2*r+1)**2*(T*T-1))+F)
 predicted=(2*Rminus/(27*(2*m-1)**2*(2*m+1)) if sg==-1 else 2*Rplus/(27*(2*m+1)**2*(2*m+3))).subs(m,r)
 assert total==predicted!=0
 print('triple replacements',r,sg,F,total)
```

The independent exact replay reproduced the finite 15-root cases and both full triple-endpoint formulas, including the exceptional-label replacements.
