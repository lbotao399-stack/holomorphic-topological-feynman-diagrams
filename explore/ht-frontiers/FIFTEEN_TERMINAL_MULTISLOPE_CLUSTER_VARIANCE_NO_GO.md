# N15 many-slope fifth-sign bound from two-cluster variance

Take the physical N15 odd antipodal boundary-origin tree with d=1 exposed direct pin and total inactive shape A=7. Allow the inactive slopes to be genuinely distinct within the fixed N15 geometry m_i, with |m_i|≤6. Suppose K₁=0 and the slopes admit a partition into two nonempty groups with weighted within-cluster variance
V_cl=Σ α_i(m_i−mbar_group)^2/7 ≤ 10^−11,
where each mbar is the α-weighted center and α_i=1/2 or 3/2 as usual. Then the exact tuned condition K₃=0 forces **K₅<−1/600** in the normalized angular convention. This is an explicit multislope neighborhood theorem, not just separate continuity at a chosen two-slope point. It still does not control distant three-or-more-cluster geometries.

## Quadratic comparison to the compressed law

On the same inactive Dirichlet angular vector ξ_i, define U,V by u(m_i)=√(1+m_i²), m_i and U₀,V₀ by replacing each slope with its group's weighted center. Write ΔU=U−U₀, ΔV=V−V₀. Conditional on the two group shares, E[ΔV]=0 exactly; since 0≤u″≤1, E[ΔU] is nonnegative and at most half of the group-share-weighted within-cluster variance. Hence E[ΔU]≤V_cl/2. The first derivatives of a monomial at (U₀,V₀) are constant given the group shares, so the conditional cancellation applies also when multiplied by any such first derivative. The 1-Lipschitz property of u and convexity of the square give E[(ΔU)^2],E[(ΔV)^2]≤V_cl by averaging Σ ξ_i(m_i−mbar)^2. Cauchy–Schwarz gives the same bound for E|ΔU ΔV|.

All U,V and U₀,V₀ have absolute value below 7, and the segment between them does too. For a mixed monomial of total degree n, ordinary two-variable Taylor expansion therefore bounds its moment change by
(1/2)[n·7^(n−1)+n(n−1)·7^(n−2)] V_cl.
The linear term uses the conditional mean estimate; the total absolute Hessian bound gives the quadratic term. Using the exact K₃ and K₅ polynomials from [the exact two-group polynomial proof](FIFTEEN_TERMINAL_ALL_BALANCED_TWO_GROUPS_NO_GO.md) (both EV and EV₀ vanish), it follows that
|K₃−K₃₀|≤250V_cl, |K₅−K₅₀|≤80000V_cl.
For example the sums of absolute homogeneous degree-five and degree-three coefficients in K₅ are 63/8 and 95/40, respectively; these bounds plus the linear term suffice. The subscript 0 denotes the centered two-group compression.

## Snap the compressed approximate tune to an exact one

The balance passes to the centers. If both centers were zero, K₃₀=1/8 would contradict |K₃₀|≤250V_cl. Otherwise write them as M>0 and −N<0, with P=MN≤36. In the compression use U₀=a+bV₀, J=1−b², G=−9+20b+5b²−14b³. The exact cubic formula is 8K₃₀/a=1−P G/(9J). Set δ=8K₃₀/a; a≥1 gives |δ|≤2000V_cl<1/2. If b≤0, the two-slope cubic is at least a/8, impossible here. Therefore 0<b<6/7 (use b≤M/(√(1+M²)+1)) and J>1/4. The small residual also forces G>0. At this same b define an exact-tune P*=P/(1−δ)=9J/G. Then P*≤72 and |P−P*|≤144000V_cl. It corresponds to a centered two-slope law of total shape seven: take a*=√(1+JP*), D*=2a*b/J and solve positive endpoints with product P* and difference D*, then choose their positive weights by balance.

The exact strong fifth gap at that tune follows from the A=7 positive polynomial R of the preceding obstruction. In its transformed coefficient row each integer is at least 168·5^10·binom(10,j) (ten integer comparisons, and equality at the last endpoint). Therefore R≥168 on b∈[2/5,1]. Also G<4 there: (1+t)^3(4−G) after b=(l+rt)/(1+t) has positive coefficients [13,24,99/16,35/32] on [l,r]=[0,3/4], and [35/32,37/16,3,2] on [3/4,1]. Since all exact cubic tunes have b>2/5, the exact ratio F(P*,b)=K₅*/a* satisfies
F(P*,b)=−bR/(440G²J²)<−1/110.

## Explicit derivative margin and actual sign

For fixed b∈(0,6/7), F(P,b)=K₅₀/a is a polynomial in P through degree two, with a²=1+JP. A direct bound on its derivative is <5000 on 0≤P≤72. To replay set d₀=2b/J<8 and
m₂=P/8, m₃=μ₃/a=P d₀/36,
m₄=(3/10)(Pm₂+a²d₀m₃), m₅=μ₅/a=(4/11)(Pm₃+d₀m₄).
They obey m₂≤9, m₃≤16, m₄≤3000; derivative bounds are |m₂′|≤1/8, |m₃′|≤2/9, |m₄′|≤100, |m₅′|≤350, using a²≤73 and (a²)′=J≤1. Expanding the exact fifth polynomial after U=a+bV gives
F=2(1−2b)a²m₂−6(b²−b+1/2)a²m₃
 + (−4b³+6b²−6b+3/2)m₄ +(−b⁴+2b³−3b²+3b/2−3/8)m₅
 + [2a²+(6b²−18b+9)m₂+(2b³−9b²+9b−15/4)m₃]/10 +9/160.
The first four derivative contributions are bounded by 37,97,1800,2800, and the remaining term by 2. This proves the stated conservative derivative limit.

Finally use the compressed a≥1 as a comparison normalization for the actual K₅:
K₅/a ≤ F(P*,b)+5000·144000V_cl +80000V_cl
 < −1/110 +720080000V_cl < −1/600.
Since a≥1 and the quantity is negative, K₅<−1/600 as claimed. The prior exact moment criterion then gives a physical simple pole rather than a leading log whenever K₁=K₃=0 in this quantitative variance class. The odd physical height factor and direct chord are nonzero and cannot alter that leading order. No global many-slope obstruction or rank claim follows.

## Exact scalar margin check

```python
from fractions import Fraction as F
from math import comb
v=[12758006688,146940452610,674233842150,1674565567875,2525680861875,2433341362500,1527968812500,627181875000,165093750000,25265625000,1640625000]
assert all(x>=168*5**10*comb(10,i) for i,x in enumerate(v))
dv=lambda n:F(n*7**(n-1)+n*(n-1)*7**(n-2),2) if n>1 else F(1,2)
assert F(5,2)*dv(3)+F(1,8)*dv(1)<250
assert F(63,8)*dv(5)+F(95,40)*dv(3)+F(9,160)*dv(1)<80000
assert F(2,5)*168/(440*16)>F(1,110)
assert -F(1,110)+F(720080000,10**11)<-F(1,600)
assert 37+97+1800+2800+2<5000
print('PASS exact cluster-variance fifth-sign margins')
```
