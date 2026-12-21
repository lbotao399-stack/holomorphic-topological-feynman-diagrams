# No shortest-action gap on a nonadjacent reciprocal-basis seam

Fix reciprocal pairs represented by k=(1,2) and l=(2,3). Write t for the cosine between them; common reciprocal length is normalized to 1. The primal Gram is
`Q=[[5−4t,8−7t],[8−7t,13−12t]]/(1−t²)`.
For −1/2<t<1/2 the shortest pairs are exactly ±k, ±l. Indeed k,l form a unimodular basis and the normalized reciprocal squared norm is p²+q²+2tpq in that basis, strictly greater than 1 whenever pq≠0 (use p²+q²−|pq|≥1), while axial multiples are immediate. This is a nonadjacent physical label basis: the transformed source labels are (3,5) and (2,3), both with second reciprocal coordinates >1 in the original lattice.

The full signed second relative Watson coefficient, after dividing by the common normalization π/(4√λ), is
`S₂=P/(54(t²−1)), P=5200t³+16t²−4060t−1351.`
The derivative of P is convex and negative at both endpoints. Thus P decreases on the open seam; P(−1/2)=33 and P(−2/5)=−1431/25, giving exactly one simple zero there. The companion exact third coefficient, with both light m1 triple groups and the light m2 simple pole included for each reciprocal mode, is
`S₃=N/[432(1−t²)²]`
with
`N=78000t⁵−16t⁴−138900t³−113017t²+286116t−116161.`
On P=0 replace N by its polynomial remainder
`−9792692256t²/105625+4756295952t/21125−14409974634/105625`,
which is strictly negative for t<0. Therefore even at the only exact cancellation of S₂, this shell survives at the next power ρ^(7/2), and the true first physical action does not exceed the geometric minimum 2πλ anywhere on the open seam. Elsewhere on it the first power is ρ^(5/2). The unequal-norm Borel jump remains separate: q(a)−q(b_source)=(21−18t)/(1−t²)>0. The zero of the real physical-minus-real-lateral-average difference moves to larger t by −ρ S₃/(2πλ S₂′)+O(ρ²), on a fixed compact subsegment containing the simple zero; S₂′>0 there.

At the two closed endpoints the full shell includes a third pair. At t=−1/2 add k+l=(3,5), with projected labels (8,5), transverse ((10−8)/√3,(6−5)/√3). Its relative S₂ is 12752/243; the original pair sum is −22/27, hence the full S₂=12554/243. At t=+1/2 add l−k=(1,1), with labels (2,1), transverse ((10−2)/√3,(6−1)/√3), via l whose cosine with l−k is 1/2. Its relative S₂ is −296/9, original pair sum 202/3, and the full S₂=310/9. Thus the closed seam is protected, without wrongly extending the two-mode asymptotic uniformly through the triple tie.

## Universal geometric reduction and its source limitation

Every pair of independent reciprocal shortest vectors in dimension two necessarily forms a unimodular basis. Their normalized cosine must satisfy |t|≤1/2, by testing k±l. If the basis were not unimodular, a nonzero coset of the ambient lattice modulo their span would admit a centered representative with both coefficients at most 1/2 in absolute value. Its squared length would be at most (1+|t|)λ²/2≤3λ²/4, a contradiction. The reduced reciprocal two-tie Gram is therefore universal as *geometry*. However, for column matrix V=(k,l), contravariantly paired source data become Vᵀa, Vᵀb_source, and V⁻¹d. The fixed labeled physical sources a=(1,1), b_source=(0,1) themselves form an integer basis, so their pointwise stabilizer is the identity. A preexisting horizontal or adjacent nonaxis coefficient cannot in general be reused by reducing only the lattice. The signed second/third phase-moment method is covariant if all transformed inputs are carried through; this new seam is one complete example, not an all-seam claim.

## Exact check procedure

For S₂ use the distinct-label cubic formula in the adjacent-seam note. For S₃ the following fully symbolic recurrence computes both separate coefficients with the physical covector, and includes circle mode 2. Save as replay.py; run `python replay.py 3 2 5 3` and `python replay.py 5 3 3 2`. Relative phases are normalized by integer endpoint labels at K=2π; K cancels exactly. No continuation in a label or repeated-label limit is invoked.

```python
import sympy as s
from math import factorial as F,comb
import sys
n,m,N,M=map(s.Integer,sys.argv[1:]); Y,K,u,z=s.symbols('Y K u z',real=True,nonzero=True)
A,B,dx,dy=s.symbols('A B dx dy',real=True)
x,y=s.symbols('x y'); i=s.I; t=s.symbols('t:3',real=True)
from functools import lru_cache
@lru_cache(None)
def Dder(labels,j,k):
 a,b=[l for l in range(3) if l!=j]
 return (-1)**k[j]*sum(s.Rational(comb(k[j],u)*F(k[a]+u)*F(k[b]+k[j]-u),1)/(labels[j]-labels[a])**(k[a]+u+1)/(labels[j]-labels[b])**(k[b]+k[j]-u+1) for u in range(k[j]+1))
def moment(p,labels):
 total=[]
 for j in range(3):
  ll=[]
  for d,coeff in s.Poly(s.expand(p.subs(t[j],t[j]+1)),*t).terms():
   degree=sum(d)+2
   c=s.re(coeff*i**(-degree))
   if c:ll.append(2*c/K**degree*Dder(tuple(labels),j,d))
  total.append(s.factor(s.together(sum(ll))))
 return s.factor(s.together(sum(total)))
eval0=lambda p:s.factor(p.subs({x:-i,y:0}))
a=s.Matrix([n,A]);b=s.Matrix([m,B]);d=s.Matrix([dx,dy])
outs=[]
for vs,I,labels in [([a,b,-b],b,[n,m,-m]),([b,a,-a],a,[m,n,-n])]:
 q=x*x+y*y; H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
 U=15*H/8+3*i*s.diff(H,x)/2+s.diff(H,y,2)/2
 D=5*H/4+i*s.diff(H,x)/2
 c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
 derv=lambda p,k:sum(comb(k,j)*c[0]**j*c[1]**(k-j)*eval0(s.diff(p,x,j,y,k-j)) for j in range(k+1))
 e=K*K*V/2
 P3=-K**3*derv(H,3)/6+K**3*V*derv(D,1)+K*K*derv(U,2)/2-e*(K*K*derv(H,2)/2-K*K*V*eval0(D)-K*derv(U,1))+e*e*(eval0(U)-K*derv(H,1))/2+(K**4*V*V/8-e**3/6)*eval0(H)
 out=moment(P3,labels); print('group',out,flush=True);outs.append(out)
q=x*x+y*y; HH=-8*(d[0]*x+d[1]*y)*((n+m)*x+(A+B)*y)/((q+9)*(q+4)**3)
Smp=8*eval0(-HH/8-i*s.diff(HH,x)/2+s.diff(HH,y,2)/2)
G=s.factor(s.together(sum(outs)+Smp));print('full',G,flush=True)


G=s.factor(G.subs({dx:A/(n*B-m*A),dy:-n/(n*B-m*A)},simultaneous=True))
out=s.factor(s.factor(G.subs({A:(N-u*n)/z,B:(M-u*m)/z},simultaneous=True)).subs(z*z,1-u*u))
print('normalized mode coefficient',out)
assert s.cancel(out-({
 (3,2):-(11700*u**5-19108*u**4-26820*u**3+64109*u**2-37872*u+8927)/(108*(1-u*u)**2),
 (5,3):(124800*u**5-76448*u**4-246180*u**3+143419*u**2+134628*u-80453)/(432*(1-u*u)**2),
}[int(n),int(m)]))==0
```

Both exact Watson evaluation orders were cold-replayed and their sum checked via rational polynomial remainder and Sturm count.
