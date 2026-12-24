# A closed all-q coefficient for a maximal bare family

Fix q≥2, d=q−2, N=2q, and L=Nd. Take N identical leaf position triples (1,1,q−1), with no hub edges. It is strict by [the maximal bare theorem](period_maximal_bare_independent_star_theorem.md), the weight-(2N+1) ray vanishes, and the exact homogeneous leading component at weight 2N=4q is
```
[ (−1)^q · 2/(2q−2)! · binom(2d,d)^N · (L!)²/(2L+1)! ] B(N,1).
```
This coefficient is nonzero for every q. Since B(N,1) has exact sign (−1)^(N/2)=(−1)^q, the leading homogeneous component is strictly positive. This is an all-q theorem, not inferred from the small coefficient table or an assertion of primitive arithmetic at unevaluated weights.

## Weighted F numerator for the heavy leaf

Multiply the normalized leaf S_d by Γ(q−1)=d!. With t the fraction at the heavy moving hub and s the ratio of the other two fractions, its parameter formula is
```
d! S_d = ∫₀¹ ds ∫₀¹ dt t^d/[D+(C−D)t],
D=s(1−s),  C=s A+(1−s)B.
```
The t-integral is rational in C,D plus the single logarithm term [s(s−1)]^d/(C−D)^(d+1) · log(C/D). The quadratic C−D=(s−r1)(s−r2) has discriminant Δ=(z−b)^2. The rational terms, and all higher-order poles multiplying log(C/D), contribute only rational-log functions after s-integration: integrating a higher pole by parts differentiates the logarithm into a rational function. The simple residues of the coefficient of log(C/D) are opposite because that coefficient decays like s^(−2). They therefore give exactly the q2 triangle T=F/(z−b), with coefficient (r1−r2) times the residue at r1. The rational-log endpoint finite parts do not affect this coefficient. Uniqueness can be seen from the first nonzero coefficient in an expansion at A=0, B generic in (0,1): T carries a term log(A)log(B)/(1−B). A rational combination of single logarithms of algebraic functions has algebraic coefficient on log(A), because the leading Puiseux exponents in A are rational constants. Thus it cannot absorb a nonzero rational multiple of T. This also allows the partial-fraction calculation, which may temporarily use logarithms of root functions, to identify the same rational F numerator as the original star recurrence.

Consequently the integer-weighted F numerator with denominator Δ^d is
```
P_d = (r1−r2)^(2d+1) Res_{s=r1} [s(s−1)]^d/[(s−r1)(s−r2)]^(d+1).
```
Use u=(s−r1)/(s−r2). The Möbius Jacobian cancels all (1−u) factors, so P_d is the coefficient of u^d in (r1−u r2)^d[(r1−1)−u(r2−1)]^d. Equivalently
```
P_d = (−1)^d Σ_{j=0}^d binom(d,j)^2 K^(d−j) L_0^j,
K=r1(r2−1), L_0=r2(r1−1),
K+L_0=A+B−1, K L_0=A B.
```
This proves P_d is a polynomial in A,B of degree at most d. Its homogeneous degree-d part at A=B=1 is (−1)^d binom(2d,d), since in the top part K+L_0=2 and K L_0=1, hence both equal 1. The derivation starts away from root coincidences and extends by the symmetric polynomial identity.

## Exact local beta evaluation

After multiplying the N weighted leaves and taking the spherical normalization, the top F^N rational numerator is P_d(A,B)^N and its diagonal pole order is R=N+2Nd−2q+2=2L+2. The outer normalization factor is (−1)^(q−1)/(2q−2)!, as the Γ(q) in angular projection cancels the global 1/Γ(q). The F^(N−1) log-degree-one input has polynomial coordinate numerator and makes no contribution to the bare universal coefficient as proved for maximal bare graphs. For the one F-derivative descent of the top input, the local coefficient at coordinate zero is obtained by Taylor expanding in z about b and using the beta identity
```
Σ_{t=0}^m binom(m,t)(−1)^(R−2−t)/(R−1−t)
 = (−1)^(R−2−m) (R−2−m)! m!/(R−1)!,
```
for each z power m≤L≤R−2. In generating form, write h=(1−u)/u. That same local sum before the common Stokes minus is the coefficient of b^(R−2) in
```
∫₀¹ u^(R−2) P_d(−h b²,(1−b)(1+h b))^N du.
```
Indeed substituting z=−hb sends A to −h b² and B to (1−b)(1+h b), while the beta power for z^m contributes exactly (−h)^m. Since deg P_d≤d, only the highest b powers can contribute to [b^(2L)]. Both substituted coordinates have top coefficient −h. Thus the coefficient is binom(2d,d)^N · h^L (N and L are even). Integrating u^(2L)h^L gives (L!)²/(2L+1)!. Coordinate one gives the same result by symmetry A↔B. The one F derivative contributes its standard additional minus in the B projection; together with the outer factor this yields the displayed coefficient.

The exact test for q=2,…,9 re-evaluates the star recurrence rather than assuming this binomial formula. In particular q=2 gives coefficient 1, q=4 gives 432/1836634525, and q=5 gives −2000000000/28405674184610153277 on the actual weight-20 bare universal B(10,1). No complete numerical primitive evaluation of this weight-20 moment is asserted here.

[Independent integer-star recurrence check](period_maximal_bare_heavy_family_root_replay.py) covers q=2 through q=10. The all-q residue proof is independent of the finite check.
