# Every top ordinary ray is attained by a strict scalar graph

For each integer q≥2 put N=2q−2. Take N independent leaves with identical position powers (1,1,q−1) at fixed anchors 0 and 1 and moving hub z, and include the two moving hub edges with position power one, but not the edge between the fixed anchors. The dual Schwinger powers are q minus the positive position powers. The total position weight is (q+1)N+2=q(N+2). A proper induced subset with h=1,2,3 hubs and s leaves carries at most (q−1)s, qs+1, or (q+1)s+2 respectively, strictly less than q(h+s−1) (in the final case s<N); no-edge cases are harmless. Hence the scalar graph converges strictly.

In repository normalization its grade-(2N) ordinary top ray coefficient is **(−1)^(q−1)/N!** times A₀[F^N], of arithmetic weight 2N+1=4q−3. Here grade counts F as 2 and each logarithm as 1. This is the highest ordinary sector, not an evaluation of its lower universal moments or the entire scalar graph.

## Star residue at A=0

Write A=|z|²,B=|1−z|², s=z−b, and choose F=4iD(z). In the q-dimensional parameter convention (position real dimension 2q), the convergent triangle H_q(1,1,q−1) has parametric integrand λ_z^m/[Γ(q−1)U] with m=q−2, U=λ_0 λ_1+Aλ_0λ_z+Bλ_1λ_z. Let its coefficient multiplying F be f(A,B). On the branch z→0,b→1−B with 0<B<1 and A→0 through positive values, the exact leading coefficient is
```
f(0,B) = −1/[Γ(q−1)(1−B)^(q−1)].
```

Proof. Set t=λ_z,y=λ_1. The boundary y=0 provides the log A term, since U=y(1−y−t+B t)+A t(1−y−t). On t bounded away from 0,1, the coefficient of log A is −t^m/[1−(1−B)t] before dividing by Γ(q−1). This follows by replacing U near y=0 by y[1−(1−B)t]+A t(1−t); the difference of the reciprocal integrals is uniformly bounded on compact t subintervals. To pass to the whole t interval, split y at (1−t)/2. In the first part λ_0≥(1−t)/2 and λ_0+Bt is uniformly bounded below for fixed B; the y integral is bounded by C_B[1+log(1/A)+|log t|]. In the second, y≥(1−t)/2 and U≥y(λ_0+Bt), giving the integrable estimate 2 log(1+(1−t)/(2Bt))/(1−t). After division by −log A these bounds apply dominated convergence, proving that the log A coefficient is −Γ(q−1)⁻¹∫₀¹ t^m/[1−(1−B)t]dt.

Polynomial division in t gives coefficient +[Γ(q−1)(1−B)^(m+1)]⁻¹ on logB within that logA coefficient; the other terms are rational in B. In the linear triangle expression rational·F + rational·logA + rational·logB + rational, F has logA coefficient −log B on this branch (from F=2[Li₂(z)−Li₂(b)]+logA[log(1−z)−log(1−b)]). The rational coefficients may be expanded in a Laurent series in A at a generic B. The parametric bound O(logA) rules out any poles in the F coefficient: at the most negative order the coefficient of logA would otherwise be a nonzero rational function times logB plus a rational function, which cannot vanish identically. The same reasoning rules out poles in the explicit logA coefficient. Matching the rational and logB parts of the finite leading coefficients proves the formula. The parametric representation is analytic for positive A,B. For A small and 0<B<1 the two formal z,b roots lie in (0,1), so the displayed Li₂ and logarithms are on their analytically continued real branches; no limit with impossible real Euclidean distances is being invoked.

## Graph residue and top coefficient

Each of the N stars contributes f(0,1−b)=−1/[Γ(q−1)b^(q−1)] at z=0. The product Γ(q−1)^N in the graph normalization cancels these star Gamma denominators. The reciprocal Γ(q) in the scalar normalization cancels the angular Γ(q), leaving the outer factor (−1)^(q−1)s^(2q−2)/(2q−2)!. The two hub powers supply 1/(AB). Hence, in the top rational coefficient R of F^N,
```
Res_{z=0} R = (−1)^(q−1) / [N! b^{N(q−2)+1}(1−b)].
```
The two iterated residues at b=0 and b=1 are +(−1)^(q−1)/N! and −(−1)^(q−1)/N!; exchanging equal anchored hub powers gives the same-pole residue at (1,1) again +(−1)^(q−1)/N!. The residue shortcut for even N in period_arbitrary_star_top_ordinary_ray.md sums the two same-corner residues and the one cross residue. This proves the claim for all q.

The actual q=5 graph realizes the ordinary weight-17 master. Its exact primitive arithmetic is in period_eight_star_top_ordinary_weight17.md; the lower unknown universal constants require the separately checked graph-combination cancellation before concluding numerical independence for a complete evaluation. Explicit finite residue controls for the q=5 case are in period_top_ordinary_ray_local_residues.py.

## Odd analogue and nonvanishing

For q≥3 set N=2q−3, use the same N leaves with position triple (1,1,q−1), and include **all three** hub edges with position power one. The fixed hub edge has length one; its Gamma factor is Γ(1)=1. The full position weight is (q+1)N+3=q(N+2); the proper h=3 upper bound is (q+1)s+3<q(s+2) since s<N, and the other bounds remain strict. The triangle coefficient f(0,B) established above is unchanged. Because N is now odd while the exterior s power is 2q−2=N+1 even, the analogous rational coordinate residue is
```
Res_{z=0}R = (−1)^q / [(N+1)! b^{N(q−2)}(1−b)].
```
Thus a0=+(−1)^q/(N+1)!, c01=−a0; reflection of the equal anchored hub weights gives a1=−a0 due to the odd change of s and F. The odd three-residue formula gives the top ordinary term
```
[(−1)^(q+1)N/(N+1)!] E_N,
E_N = A₀[F^(N−1)(X²/2−Y²)].
```
The nondiagonal coordinate density orbit is A⁻¹,B⁻¹,(AB)⁻¹. Averaging the odd-ray master under this orbit gives exactly
```
E_N = −(1/3)∫ F^(N−1)·[A X²+B Y²+(1−A−B)XY]/(AB) d²z/π.
```
Indeed inversion within the pole-A stabilizer replaces X²/2−Y² by XY−Y² after averaging; the other orbit weights give XY−X² against B⁻¹ and −XY against (AB)⁻¹. The displayed real quadratic form is positive definite off the real axis because A,B>0 and its determinant is AB−(1−A−B)²/4=−s²/4>0. It is nonzero on an open set where F also does not vanish. Thus E_N has strict sign (−1)^((N+1)/2). Absolute convergence is already ensured by the simple pole theorem. For the even ray, A₀[F^N] has strict sign (−1)^(N/2) directly. In both scalar families the sign of the rational coefficient matches the sign of the ray, so the actual highest ordinary homogeneous component is strictly positive. Therefore **every** top ray at every N≥2 is attained by an explicit strict scalar graph, and this existence statement needs no assumptions about relations among zeta values.
