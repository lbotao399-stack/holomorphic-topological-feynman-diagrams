# General physical top-Watson angular identities in the reflection-odd family

Use the exact distinct-node top-phase generator proved in hepp_HT_torus_distinct_node_top_phase_watson_generator.md. Assume the equal-norm reflection family of hepp_HT_torus_reflection_invisibility_classification_and_generic_action.md. All unmatched reciprocal modes have distinct nonzero absolute source labels, so the generator applies. Work in the normalized reciprocal frame and set
\[
P=|a+b|^2,\quad Q=|a-b|^2,\quad
p=(a+b)_x=\sqrt P\,\cos\theta,\quad q=(a-b)_x=\sqrt Q\,\sin\theta,\quad d=\kappa(a-b).
\]
The quantity Q in these formulas is only a scalar source norm (not the external Gram). The opposite source pairings imply d is indeed this multiple because \(a+b\perp a-b\). In the following formulas divide out the common \(\kappa\), and call \(c=\cos\theta\). The exact top K² coefficient of S4 is
\[
\frac{2pq}{243}\left[-369P+599Q+968(P-Q)c^2\right].
\]
The exact top K⁴ coefficient of S6 is
\[
-\frac{pq}{2187}\big[
3267P^2-15366PQ+7599Q^2
+(-21900P^2+87440PQ-30564Q^2)c^2
+8744(3P-Q)(P-3Q)c^4\big].
\]
These are actual physical Watson coefficients at their highest allowed phase degree; remaining lower phase-degree terms are not determined by this theorem. In particular, the top spin-four coefficient in the first expression and the top spin-six coefficient in the second, with \(\kappa\) restored, are respectively
\[
\kappa\,\frac{242}{243}\sqrt{PQ}(P-Q)\sin(4\theta),
\qquad
-\kappa\,\frac{1093}{8748}\sqrt{PQ}(3P-Q)(P-3Q)\sin(6\theta).
\]
Here C4 or C6 shell averaging kills all lower spins of those highest-K sectors. Their source-angle zeros agree with the regular angular source matching, by direct calculation, rather than by extrapolating the ordinary Taylor hierarchy to the poles.

## Exact algebraic proof

The generator reduces to a small rational coefficient problem. For positive-exchange centers label \(a,b,-a,-b\) by \(\pm1,\pm2\), respectively; let \(M=(P+Q)/4\), \(n=(p+q)/2,j=(p-q)/2\). Their mutual inner products are \(M\) or \((P-Q)/4\) with sign from the representatives; \(d\cdot a=Q/2\), \(d\cdot b=-Q/2\) at \(\kappa=1\). Substitute \(z=-iv\) into the top generator to use exact real polynomial arithmetic. For an endpoint center \(c_r\), \(x_r=(c_r)_x\), \(g_r=d\cdot c_r\), and paired I, its multiplier is
\[
\frac{2(q-vg_r)(x_I-v I\cdot c_r)}
{(-1+2vx_r-Mv^2)(3+2vx_r-Mv^2)} .
\]
The other linear denominator factors are \((x_r-x_s)-v(M-c_r\cdot c_s)\). For a polynomial \(B(v)=\sum b_i v^i\) with \(b_0\ne0\), inverse coefficients obey \(u_0=1/b_0\), \(u_j=-(\sum_{i≥1}b_i u_{j-i})/b_0\). This supplies a small exact algorithm without differentiation of the full multiple-pole kernel. Weight the cubic group coefficient at v^j by \(-2(-1)^{j/2}\). For the simple m2 top term, weight v^(j−2) by \(8(-1)^{(j-2)/2}\); its rational multiplier is
\[
\frac{pq(3-Mv^2)}
{[9-(6M+4n^2)v^2+M^2v^4][9-(6M+4j^2)v^2+M^2v^4]} .
\]
All variable linear denominators divide powers of \(p,q,p+q,p-q\). Combine at a common denominator and reduce numerator and denominator modulo the projection relation \(Pq^2=Q(P-p^2)\); the reduced identities give the two displayed polynomials after \(p^2=P c^2\). Finally \(pq=\sqrt{PQ}\cos\theta\sin\theta\), and extraction of sin4 and sin6 uses the factors 1/8 and 1/32 of \(\cos\theta\sin\theta\cos^2\theta\) and \(\cos\theta\sin\theta\cos^4\theta\), respectively. The exact executable asserts the symbolic identities, and independently composes the top-spin shell coefficients of the previous square and hex fixtures.

## Consequences at all reflection-family first-unmatched ties

The earlier exact tie classification leaves cancellation of S2 only if the geometric shortest shell is square with both pairs unmatched or hexagonal with all three pairs unmatched, and S3 always then cancels as well.

* **Square:** if \(P=Q\), rotated source lines match, and the entire exact observable vanishes by the known cyclic rotation criterion. If \(P\ne Q\), the shell's K² S4 coefficient above is nonzero: the sine values agree on both pairs and cannot vanish, since \(\sin4\theta=0\) would make the reflection a symmetry mirror of the square reciprocal lattice and every vector matchable.
* **Hexagonal:** if \(P=3Q\) or \(Q=3P\), rotated source lines match, and the entire exact observable vanishes by the three-axis sine cancellation. Otherwise the shell's K⁴ S6 coefficient above is nonzero: the sine values agree on the three pairs and cannot vanish, since \(\sin6\theta=0\) puts the reflection along a hexagonal lattice mirror and every vector would be matchable.

For these square/hex cases the compound finite Watson coefficient, divided by \(\kappa\), is a finite Laurent polynomial in K with **algebraic** coefficients. Indeed choose two unimodular shortest reciprocal basis vectors; their source projections are integers, and their mutual cosine is 0 or ±1/2. The remaining normalized source coordinates are therefore algebraic in this integer frame, and \(d/\kappa=a-b\) is algebraic too. Gaussian moments and differentiated simplex moment coefficients are rational combinations of those data and i. Since \(K=2\pi\) is transcendental, one nonzero top coefficient rules out cancellation between different phase powers. This proves that **every nonmatched-source square tie has exact first S4**, and **every nonmatched-source hex tie has a nonzero coefficient by at latest S6**, with no further exponential gap above the first unmatched action. The latter does not prove that S4 and S5 vanish universally in every such hex family; those cancellations have been proved by full direct receipts in a concrete hex fixture.

Combining with the earlier noncancelling S2 cases and the exact vanishing rotated cases now resolves the first-unmatched **action** throughout the reflection-odd family. A possible gap above the geometric action can still arise if shorter modes are matchable, as established previously; the present result rules out a new gap above the first unmatched length. The theorem does not extend to repeated projections or nonreflection sources.

## Exact replay
Standalone [exact replay](hepp_HT_torus_reflection_top_Watson_harmonics_general_replay.py).