# Eventual positive-cone obstruction for every finite path-cotree separator packet

## Main statement and scope

Take any finite collection of strict endpoint-balanced K3,3+e separator rays obtained by repeating a fixed cotree shift per source (different rays may use different cotrees). Assume the endpoint sums stay balanced; each completed tetrahedron then has affine Schwinger indices and evolves by a fixed tetrahedron cotree shift. **Assume that the complement of each such tetrahedron cotree is a path**, not a star. Then, for all sufficiently large q, each source period has strictly positive rational (constant) coefficient in its formal (1,ζ3,ζ3²) polynomial. Thus no nonzero nonnegative combination of this finite collection, even with coefficients chosen separately at each q, can isolate the formal ζ3 or ζ3² axis at sufficiently large q. It is not a claim about star-complement shifts, adaptively changing the directions, infinitely many rays, or numerical odd-zeta independence.

The argument uses the following general tetrahedron result. For any fixed path-complement cotree shift of a convergent positive indexed K4 period, its ζ3 slope obeys |b_q|=O(q^C·4^(−q)) for some fixed C, whereas the actual positive period has qth-root limit 1. Consequently its constant part I(q)−b_q ζ3 is strictly positive eventually.

## Exact finite-defect slope lemma

Set n=q−2 and consider a normalized radial wheel histogram of multiplicities m_j∈{0,1,2,3} at j=0,…,n, padding with zeros as necessary. Write N=Σm_j and T={j:m_j=3}. Put S(z)=∏_(m_j<2)(z−j)^(2−m_j), F_j=j!(n−j)!, and
 A_t=S(t)/[F_t² ∏_(r∈T,r≠t)(t−r)]  (t∈T).
Define G_t(j)=(-1)^(n−t+j)(n−t+j)!(n+t−j)!/F_j². Let P_t(z) be the polynomial quotient of S(z) on division by ∏_(r∈T,r≠t)(z−r); take it as 0 if the fraction is proper. Then the normalized radial ζ3 slope **before** the wheel factorial prefactor is exactly
  [12(-1)^(N+1)/(2n+2)!] Σ_(t∈T) A_t Σ_(j=0)^n G_t(j) P_t(j).
It is zero if T is empty. This extends the earlier one/two triple identities and permits missing nodes and arbitrary triple positions.

### Derivation

Use the exact wheel Laurent-pair convention with multiplier M(z)=K z∏_(j=−n)^n(z−j), K=2/(2n+2)!. M vanishes at every possible shift, so no order-three pole contributes. Only (3,2),(2,3),(3,3) pairings contribute to ζ3. Combining their signs gives 6(−1)^(N+1) Σ_t A_t [−Σ_j p_(j,2) M'(t−j)+Σ_(r∈T) A_r M''(t−r)/2].

For fixed t write R_t(z)=S(z)/∏_(r≠t)(z−r). At a nontriple j (including single/missing, for which numerator S vanishes) the bracket's contribution divided by K is G_t(j)R_t(j). Its self term at t comes from M''(0), and likewise contributes G_t(t)R_t(t). For another triple r, let ρ_r be the residue and C_r the regular term of R_t at r. The sum of its order-four and order-five pieces divided by K is
 G_t(r)[C_r+ρ_r L_t(r)],
 L_t(r)=H_(n−t+r)−H_(n+t−r)−2(H_r−H_(n−r)).
To see the cancellation, put h=t−r. Then A_r=−ρ_r/(h F_r²) and p_(r,2)=A_r[C_r/ρ_r+1/h−2(H_r−H_(n−r))]. Substitute M'(h)/K=h G_t(r)F_r² and M''(h)/(2K)=G_t(r)F_r²[1+h(H_(n+h)−H_(n−h))]. The 1/h terms cancel and yield exactly the regular/residue expression.

The combined bracket is therefore a linear functional of R_t. It annihilates each simple proper term 1/(z−r): the Lagrange resolvent
 Σ_j G_t(j)/(z−j)
 = [∏_(i=1)^(n−t)(z+i) · ∏_(i=1)^t(z−(n+i))]/∏_(j=0)^n(z−j)
has finite part G_t(r)L_t(r) at r, so Σ_(j≠r)G_t(j)/(j−r) cancels the added regularization. The identity of the resolvent follows from equality of residues and decay at infinity. Only its polynomial argument P_t survives, proving the formula including the global parity.

## Why a path cotree gives exponential slope decay

Choose the wheel hub at a middle vertex of the complementary spanning path. For example use tree path 3–0–1–2, hub 0, rim order 1,2,3. The cotree increment raises spoke 02 and rims 23,31; rim 12 stays fixed. The wheel cumulative centers (using the repository indices convention) have increments (−1,0,0) and the interval radii increments (0,1,1). After subtracting the common minimal left endpoint and dividing by two, the first interval has two fixed endpoints, and the other two have fixed left endpoints and right endpoints advancing by one per q. By convergence the maximum normalized node is ≤n=q−2. Hence for large q all nodes in the bulk are double, and every single, missing, or triple node lies within a fixed number of sites of 0 or n. All defect counts and polynomial degrees in the radial lemma are bounded independently of q.

For a triple t near either end, F_t ≥ n!/n^C and |A_t|≤n^C/(n!)²: the numerator has fixed degree with roots of size O(n), and all integer denominator differences are at least one in absolute value. Each quotient P_t has fixed degree and polynomially bounded coefficients by monic polynomial division on fixed-degree polynomials with O(n)-sized roots. For fixed k, the moments Σ_j G_t(j)j^k are the Laurent coefficients at infinity of the rational resolvent just displayed. Its numerator roots lie in [−n,2n], and its denominator roots in [0,n]. The first k normalized coefficients of these products are O(n^(2k)), and the same fixed-order polynomial bound holds for the quotient series by recursive inversion. Thus Σ_j G_t(j) P_t(j)=O(n^C).

The wheel factorial prefactor has exactly four factorials increasing by one per q (two fixed spoke powers in Γ(q−spoke) and two increasing rim powers); the other two factorials are constant. This is O((n!)⁴ n^C). The slope lemma thus bounds the actual slope by O(n^C (n!)²/(2n+2)!)=O(q^C·4^(−q)), using the elementary central binomial bounds. The actual period is the positive moment ∫R^(q−q0)dμ, with R=t^cotree/U and essential supremum 1 from dominance of that cotree monomial. Therefore I(q)^(1/q)→1, and I(q)−b_q ζ3>0 eventually even if b_q has varying sign. Only the finite value of ζ3 enters this comparison.

## Application to strict balanced separator sources

Continued endpoint balance plus the same strict nontrivalent conditions permit the exact tetrahedron factorization at every level. The completed labels vary affinely by the weighted separator formula. Each affine slope is integral; the bounds 0<α_i(q)<q at every level force its slope to be 0 or 1. Their completed label sum is 3q, so there are exactly three 1's. The persistent proper-subgraph convergence forces this three-edge increment support to be a cotree: test its three-edge complement, whose indices do not grow, and hence whose cycle rank must be zero. Impose the stated restriction that both complements are paths. Then both K4 rational intercepts are eventually positive and the separator prefactor is strictly positive. The source's constant coefficient is their product times that prefactor, so is eventually positive. A maximum over finitely many rays yields a uniform threshold for the claimed positive-cone obstruction.

Exact scoped regression against wheel.period for the general radial lemma, including synthetic cases with missing, single and multiple triple nodes. Runtime about 0.43s; the proof above is symbolic and not fitted from these fixtures:
```python

from fractions import Fraction as F
from math import factorial as fact
from wheel import period
import sympy as s
x=s.Symbol('x')
for H in [(1,2,3,3,2,2,0),(3,1,3,2,3,2,1,0),(1,3,2,2,3,2,3,2),(0,3,2,2,3,2,2,1),(2,3,2,2,3,2),(1,3,2,2,3,2),(2,2,2,2,3,2)]:
 n=len(H)-1;q=n+2
 Ts=[k for k,j in enumerate(H) if j==3]
 N=sum(H)
 S=s.sympify(s.prod((x-i)**(2-m) for i,m in enumerate(H) if m<2))
 val=0
 for i in Ts:
  A=F(S.subs(x,i),s.prod(i-j for j in Ts if j!=i)*(fact(i)*fact(n-i))**2)
  R=s.div(S,s.prod(x-j for j in Ts if j!=i),x)[0]
  L=F(0)
  for j in range(n+1):
   G=F((-1)**(n-i+j)*fact(n-i+j)*fact(n+i-j),(fact(j)*fact(n-j))**2)
   L+=G*F(R.subs(x,j))
  val+=A*L
 val*=F(12*(-1)**(N+1),fact(2*n+2))
 got=dict(period(q,H)).get(3,0)
 assert val==got,(H,val,got)
 print(H,val)

```
