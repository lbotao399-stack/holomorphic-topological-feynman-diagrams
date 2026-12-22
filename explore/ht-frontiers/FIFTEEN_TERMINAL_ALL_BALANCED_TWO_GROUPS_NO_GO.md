# N15: analytic fifth-moment obstruction for every balanced two-slope law

Use the odd N15 antipodal boundary-origin regime with exactly one direct exposed attachment (d=1), and total inactive Dirichlet shape A=7. This note allows any two different inactive slopes with any two positive group shapes summing to seven (hence includes all permissible attachment groupings). It proves that K₁=K₃=0 forces K₅<0. The two slopes are treated as a grouped law; distinct physical nearby splits have the same strict sign locally by continuity, but this is not a theorem for all three-or-more-slope laws. As in preceding notes, K_n=κ_n/E[v^(n/2)] with Beta(7/2,1/2) for the radial fraction; the normalization is positive.

## Reduction to one scalar b

On K₁=0 the two non-equal slopes are M>0 and −N<0, with Dirichlet group parameters chosen to balance the mean. Let V be their Dirichlet average, so E[V]=0. The corresponding U is affine in V, U=a+bV, with
b=(√(1+M²)−√(1+N²))/(M+N)=(M−N)/(√(1+M²)+√(1+N²)), |b|<1,
a=E[U]>0.
Put P=MN, D=M−N, J=1−b². The two endpoint identities (a+bM)²−M²=(a−bN)²−N²=1 give D=2ab/J and a²=1+JP.

Let μ_n=E[V^n], so μ₀=1 and μ₁=0. The elementary shifted-Beta integration by parts with diffusion polynomial (M−V)(V+N)=P+DV−V² gives
(7+n) μ_(n+1)= n(P μ_(n−1)+D μ_n).
The integration-by-parts endpoint factor vanishes because both shape parameters are positive, even when the bare density diverges there. In particular μ₂=P/8, μ₃=2Dμ₂/9. The cubic normalized moment is
K₃=a/8+a(1−2b)μ₂−(b²−b+1/2)μ₃.
If b≤0, then D≤0, μ₃≤0 and all three terms are nonnegative with the first strictly positive. Thus a K₃ tune has b>0. Substitute D and solve K₃=0:
P=9J/G, a²=(G+9J²)/G, G=−9+20b+5b²−14b³.
Necessarily G>0. Moreover G is increasing on [0,2/5] and G(2/5)=−137/125, so every tune has 2/5<b<1.

## Exact K₅ reduction and positivity certificate

Use the coefficient compiler with the active function √[(1+t)/(1−t)]=(1+t)(1−t²)^−1/2. For d=1,A=7 the exact degree-five formula after using E[V]=0 is
K₅=E[−VU⁴+2V²U³−3V³U²+(3/2)V⁴U−(3/8)V⁵]
 +(1/10)E[2U³−9VU²+9V²U−(15/4)V³]+(9/160) E[U].
The radial ratios supplying these terms are E[v^(3/2)(1−v)]/E[v^(5/2)]=1/10, and E[v^(1/2)(1−v)²]/E[v^(5/2)]=3/80. This is the complete angular K₅, not a signed numerator sample.

For exact replay, replace E[U^r V^s] in this formula by Σ_{i=0}^r binom(r,i)a^(r−i)b^i μ_(s+i), use the shifted-Beta recurrence above through μ₅, and then substitute D=2ab/J, P=9J/G and a²=(G+9J²)/G. Dividing by a leaves only integer powers of a². Multiplication by 440 G² J³ gives −b J R(b), with R in ascending coefficient order
[−4068,23642,−20978,−24387,34448,−641,−12342,7259,−2128,−2009,1372].
Thus K₅/a=−b R(b)/(440 G² J²). The identity was evaluated with exact polynomial rational arithmetic; the recurrence and binomial formula are an independent short replay recipe without any symbolic factor-solving.

For a positive coefficient certificate on the entire allowed interval, substitute b=(2/5+t)/(1+t). The coefficients of 5^10 (1+t)^10 R((2/5+t)/(1+t)), in ascending t order, are exactly
[12758006688,146940452610,674233842150,1674565567875,2525680861875,2433341362500,1527968812500,627181875000,165093750000,25265625000,1640625000].
This follows by expanding each monomial of R separately; every listed integer is positive. Hence R(b)>0 on [2/5,1], including b=1 by its positive endpoint value. All other factors of K₅/a have fixed signs on the tuned range, so K₅ is strictly negative.

This rules out a leading logarithm for every grouped balanced two-slope N15 antipodal tune, regardless of how the two positive group weights are assigned, even if treated as continuously varying. The first surviving candidate is the K₅ simple pole; the odd physical ℓ factor cannot remove it. In a local physical distinct split near a specific two-group tune, the strict K₅ sign persists by continuity if the first two conditions are retuned. No generic N15, all-count, or differential-rank conclusion follows.

## Independent exact rational replay

```python
import sympy as s
from math import comb
b,a,t=s.symbols('b a t',real=True)
J=1-b*b; G=-9+20*b+5*b*b-14*b**3; P=9*J/G; D=2*a*b/J
m=[s.Integer(1),s.Integer(0)]
for n in range(1,5):m.append(s.cancel(n*(P*m[n-1]+D*m[n])/(7+n)))
def mom(i,k):return sum(comb(i,z)*a**(i-z)*b**z*m[k+z] for z in range(i+1))
f=-mom(4,1)+2*mom(3,2)-3*mom(2,3)+s.Rational(3,2)*mom(1,4)-s.Rational(3,8)*m[5]+(2*mom(3,0)-9*mom(2,1)+9*mom(1,2)-s.Rational(15,4)*m[3])/10+s.Rational(9,160)*a
F=s.cancel(f/a);top,bot=s.fraction(F)
def sub_a2(p):
 return sum(c*(1+9*J*J/G)**(j//2) for (j,),c in s.Poly(p,a).terms() if j%2==0)
assert all(j%2==0 for p in [top,bot] for (j,),c in s.Poly(p,a).terms())
rr=[-4068,23642,-20978,-24387,34448,-641,-12342,7259,-2128,-2009,1372]
R=sum(c*b**k for k,c in enumerate(rr))
assert s.cancel(sub_a2(top)/sub_a2(bot)+b*R/(440*G**2*J**2))==0
q=s.Poly(s.expand(sum(c*(2+5*t)**k*5**(10-k)*(1+t)**(10-k) for k,c in enumerate(rr))),t)
v=[q.nth(k) for k in range(11)]
assert v==[12758006688,146940452610,674233842150,1674565567875,2525680861875,2433341362500,1527968812500,627181875000,165093750000,25265625000,1640625000]
print('PASS exact two-group moment reduction and all eleven positive coefficients')
```
