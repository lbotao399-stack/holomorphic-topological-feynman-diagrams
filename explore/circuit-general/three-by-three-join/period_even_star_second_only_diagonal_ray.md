# The even-star next-to-top ordinary sector is purely diagonal

Use A0=1/(zb), A1=1/[(z−1)(b−1)], M=1/[z(b−1)], b=z̄, X=log|z|² and Y=log|z−1|²; all integrals use d²z/π. Let N≥4 be even. In the [independent-star Stokes reduction](period_odd_star_second_ordinary_ray.md) the entire weight-2N homogeneous sector is a rational multiple of the diagonal universal B(N,1)=−(1/2)∫F^N/(z−b)^2. In particular the ordinary fixed-letter contribution at this weight vanishes numerically, not merely modulo lower-weight products.

## Vanishing of odd-F linear-log ordinary cells

For odd k≥1 the same-pole cells A0 F^k X and A0 F^k Y integrate to zero by conjugation. Under inversion z↦1/z the mixed measure M d²z becomes (A0−M)d²z, F^k flips sign and X→−X. Therefore ∫M F^k X equals its own negative and is zero. Reflection z↦1−z exchanges M and its conjugate, sends F↦−F and Y↦X. Conjugation then shows ∫M F^k Y=∫M F^k X=0. All these integrals converge, since F vanishes to first order times logs at the three singular endpoints.

## A cubic logarithm identity for the exceptional emission

For even n≥2 write L_pq=∫A0 F^n X^pY^q for p+q=3. Inversion gives L30=0 and L12=L21. In fact L03=L12 as well. For H=Y² or H=XY, integrate ∂_z(F^(n+1)H/b). The three small/large circle integrals vanish by the endpoint decay of F^(n+1); the singularities are only at 0,1,∞. Use ∂_zF=X/(z−1)−Y/z and ∂_zY=1/(z−1), ∂_zX=1/z. The derivative-H terms are the just-proved odd-F linear-log cells and vanish. Thus
```
L03 = ∫ conjugate(M) F^n X Y²,
L12 = ∫ conjugate(M) F^n X² Y.
```
For even n the mixed kernel can be replaced by its conjugation-symmetric part, which is invariant under z↦1−z; this reflection sends X Y²↔X² Y. Hence L03=L12=L21.

## Degree accounting in the graph reduction

For weight 2N an ordinary cell in the standard degree range n+p+q≤N must have F degree N−1 (odd) and one logarithm. It vanishes by the linear-log identity. The only way to exceed that degree range is the log primitive for the odd-F diagonal simple coordinate pole. Its two already-simple ordinary emissions have even F degree, so the only possible weight-2N exceptional case has F degree N−2 and three logarithms. The original diagonal term then had one logarithm, X^uY^v with u+v=1. For the pole at b=0 the two emitted ordinary cells, up to a common coefficient, have difference
```
∫ F^(N−2) [ A1 X^(u+2) Y^v − A0 X^(u+1) Y^(v+1) ].
```
For the pole at b=1 the difference is
```
∫ F^(N−2) [ A1 X^(u+1) Y^(v+1) − A0 X^u Y^(v+2) ].
```
Reflecting A1 to A0, all four choices either cancel identically or reduce to a signed L03−L21; thus they all vanish. The remaining ordinary terms from that primitive already lie in the standard degree range. This handles every possible ordinary cell at weight 2N. For a diagonal universal m+d≤N and weight 2m+d=2N force m=N,d=0, the stated bare diagonal period.

This theorem explains the separately checked cancellation of the 2,815 weight-16 ordinary words in the strict q5 eight-star graph, even though its actual weight-16 diagonal contribution is nonzero. The proof is independent of any transcendence or single-valued-MZV rank result.

