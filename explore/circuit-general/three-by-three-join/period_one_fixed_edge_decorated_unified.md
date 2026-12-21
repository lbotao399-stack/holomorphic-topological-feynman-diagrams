# Exact decorated one-fixed-edge scalar period identities

Use one convention throughout: \(b=\bar z\), \(s=z-b\), \(A=|z|^2\), \(B_0=|1-z|^2\), \(X=\log A\), \(Y=\log B_0\), and \(F=4iD_{\rm BW}(z)\) (positive holomorphic letters \(dz/z,dz/(1-z)\) and \(F=L_{01}^{\rm sv}-L_{10}^{\rm sv}\)). All plane measures below are \(d^2z/\pi\). Let \(N\ge3\) be odd and define
\[
 J_N[P]=\int F^N P/s,\qquad A_n[P]=\int F^n P/A,\qquad B(m,P)=-\tfrac12\int F^mP/s^2.
\]
The last formula applies here to even \(m=N+1\). For \(N=2q-1\) the pure simplex degree-lift positive weighted graph sum with a single fixed unit edge has scalar \( (-1)^{q-1} J_N[1]/(2q-2)!\). Its common log-decorated variant is the same factor times \(J_N[P]\). This last assertion comes from differentiating the common analytic hub-edge reweighting of the finite sum, in the Gamma-free convention for varied powers. A mixed-log-decorated graph is not an undeformed no-log graph.

## Convergence and primitive transfer rules

At an ordinary puncture \(F=O(r(1+|\log r|))\), and uniformly across the real axis \(F/s=O(1+|\log r|)\) near that puncture. This follows by the dilogarithm series and its derivative or the standard Bloch–Wigner differential, plus reflection at 1. Inversion gives the corresponding inverse-radius estimates at infinity. These bounds prove absolute integrability of the displayed integrals including one further simple pole, after multiplying by any fixed finite log degree. They also make the contour terms below vanish: in a primitive \(F^N P/s\) the small-circle flux is \(O(r^N\operatorname{polylog}r)\); at infinity it is \(O(r^{-N}\operatorname{polylog}r)\), even before multiplying by the coordinate in the radial vector field. The real line is a removable locus off punctures since the odd \(F\) vanishes linearly there. All equations can be integrated on a large disk minus the two small fixed-puncture disks before taking the limits.

Let \(P^\sigma(X,Y)=P(Y,X)\), \(R=z\partial_z+b\partial_b\). The identities \(RF=-sX/B_0,\ Rs=s,\ RX=2,\ RY=2+1/(z-1)+1/(b-1)\) give the exact radial recursion
\[
 J_N[P]=N A_{N-1}[Y P^\sigma]-2 J_N[P_X+P_Y]-2 V[P_Y],
 \quad
 V[Q]=\int\frac{F^N Q}{s(b-1)} .
\]
Here reflection \(z\to1-z\) takes the radial \(X/B_0\) term to \(Y/A\), and because \(F^N/s\) is conjugation-even, the other two simple fractions combine exactly. Conjugation also gives \(\int F^{N+1}Q/(b s)=\frac12A_{N+1}[Q]\); the \((b-1)^{-1}\) version is \(\frac12A_{N+1}[Q^\sigma]\).

For completeness this is a recursive finite period algorithm for **every** coordinate-log polynomial, with a rigorous weight bound. Let \(U_{p,q}=\int F^N X^pY^q/(s b)\), \(V_{p,q}=V[X^pY^q]\). Applying the tangential derivative \(\partial_z+\partial_b\) to \(F^N X^{p+1}Y^q/s\), and discarding ordinary same-pole odd \(F\) integrals (zero by conjugation), yields
\[
 2\big[(p+1)U_{p,q}+q V_{p+1,q-1}\big]
 =N A_{N-1}[X^q Y^{p+2}-X^{p+1}Y^{q+1}].
\]
When \(q=0\) the second term is absent. For \(q\ge1\), use \(X/(b-1)-Y/b=-\partial_bF\) and integrate by parts to get
\[
 \begin{aligned}
 (N+1)(V_{p+1,q-1}-U_{p,q})={}&-2B(N+1,X^pY^{q-1})\\
 &+\tfrac p2 A_{N+1}[X^{p-1}Y^{q-1}]
  +\tfrac{q-1}2 A_{N+1}[X^{q-2}Y^p].
 \end{aligned}
\]
A zero multiple with a negative exponent is omitted. Solve for \(U_{p,q}\) using the nonzero divisor \(p+q+1\), and use \(V_{p,q}=-U_{q,p}\) by fixed-endpoint reflection. All right-hand blocks have ordinary weight \(2N+p+q+1\), using the fixed-letter Fourier weight of \(A_n\) and the normalized square branch-jump weight \(2m+\deg Q\) for \(B(m,Q)\). Thus \(U,V\) are homogeneous in this arithmetic presentation and the radial recursion places \(J_N[P]\) in weights \(2N,\ldots,2N+d\) for \(\deg P=d\). No use of numerical independence is needed to establish those motivic/word-weight coordinates.

## Univariate deformation and first mixed families

For \((1-N)/2<\operatorname{Re}t<(N+1)/2\), the same origin radial identity reads
\[
 (1-2t)\int F^N A^{-t}/s
 =N\int F^{N-1}Y B_0^{-t}/A .
\]
Both sides are holomorphic in this strip and the real branch of the positive base \(A^{-t}\) is used. Inversion makes the left integral invariant under \(t\to1-t\). Differentiating at zero gives the full formula
\[
 J_N[X^p]=N\sum_{k=0}^p \frac{p!}{k!}(-2)^{p-k} A_{N-1}[Y^{k+1}].
\]
Each right-hand term is a single-valued MZV via the fixed-letter Stokes/associator proof in [the single-valued reduction](period_one_fixed_edge_single_valued.md), so every even band is ordinary-decomposable.

For the mixed polynomial \(Q=(XY)^r\), \(r\ge1\), the radial recursion simplifies to
\[
\begin{aligned}
 J_N[(XY)^r]={}&N A_{N-1}[Y(XY)^r]-4rJ_N[X(XY)^{r-1}]\\
 &+\frac{2r}{N+1} B(N+1,(XY)^{r-1})
 -\frac{r(r-1)}{N+1}A_{N+1}[Y(XY)^{r-2}].
\end{aligned}
\]
The last term is absent for \(r=1\). Indeed the reflection-averaged extra denominator is
\(\int (F^N/s)[Q_Y/(b-1)-Q_X/b]\), equal to \(-r/(N+1)\int (XY)^{r-1}\partial_b(F^{N+1})/s\). Integrating by parts, \(\partial_b(1/s)=+1/s^2\) produces \(-2rB/(N+1)\) in that extra denominator. The derivative of \((XY)^{r-1}\) reduces under conjugation to equal half-same-poles, one \(Y/A\), one \(X/B_0\), then reflection combines them; the radial recursion subtracts this extra denominator, giving precisely the displayed signs. This also checks the branch and plane normalization of the diagonal transfer.

The leading even weight \(2N+2r\) therefore has ordinary primitive quotient equal to \(2r B(N+1,(XY)^{r-1})/(N+1)\): the lower-degree \(J\) is at most weight \(2N+2r-1\), and the even fixed-letter \(A\) terms are single-valued and hence ordinary-decomposable. In particular for \(N=7,r=2\), the anharmonic average is \(XY\mapsto (X^2-XY+Y^2)/3\), since inversion and reflection preserve the diagonal moment at even \(m\). After multiplying by the dimension-eight graph normalization \(-1/720\), the primitive quotient of the leading weight eighteen is exactly \(-B(8,I_2)/4320\). Its nonvanishing follows from [the exact ordinary primitive coaction](period_weight18_B31_indecop.md) for \(B(8,I_2)\); it is a statement about the log-decorated positive-multinomial family, not about a bare fixed-edge graph.

## Independent exact and numerical control: q2, N3, r1

There is just one unit-leaf allocation (\((1,1,1)\) on each of three leaves). Multiplying the full decorated \(J_3[XY]\) by \(-1/2\) gives the actual q2 graph scalar
\[
 -\frac{100224}{875}\zeta(2)^4
 +1224\zeta(3)\zeta(5)
 +\frac{1728}{5}\zeta(5,3)
 -756\zeta(7)+288\zeta(3)^2.
\]
The exact ordinary Fourier/EDS replay [`period_q2_fixed_edge_mixed_log_EDS.py`](period_q2_fixed_edge_mixed_log_EDS.py) regenerates the diagonal \(B(4,1)\) from the square branch-jump polynomial and verifies the five-coordinate formula with no external table. Its Hölder interval replay gives outward bounds 353.9073675001852473537990652 to 353.9073675001852473537990683. The independent direct upper-disk quadrature [`period_q2_fixed_edge_mixed_log_position.py`](period_q2_fixed_edge_mixed_log_position.py), reflecting to the lower disk and mapping the exterior by inversion, evaluates the full log-decorated integrand as \(353.9073675002671\) at the largest displayed grid. The numeric integration is a cross-check, not a substitute for the exact word identity.


## Universal top map and no-Gram realization of arbitrary diagonal insertions

For any homogeneous \(P\) of degree \(d>0\), the top-weight contribution of the one-edge logarithmic master is, modulo fixed-letter same-pole masters,
\[
 \left.J_N[P]\right|_{2N+d}\equiv
 \frac4{d(N+1)}B(N+1,\partial_X\partial_Y P).
\]
This is the exact coefficient in the homogeneous decomposition, not asymptotic. To prove it, on the monomial \(X^aY^b\) only the term \(-2b V_{a,b-1}=2b U_{b-1,a}\) in the radial recursion can produce a diagonal master at this weight. In the tangential equation solved for \(U_{p,q}\), its diagonal part is \(2q B(N+1,X^pY^{q-1})/[(N+1)(p+q+1)]\), directly from the displayed transfer equation. Set \(p=b-1,q=a\), use reflection symmetry of the even diagonal moment, and note \(p+q+1=a+b=d\). This yields \(4ab B(N+1,X^{a-1}Y^{b-1})/[d(N+1)]\), with zero coefficient if either exponent is zero. The residual \(J[P_X+P_Y]\) cannot reach this weight by the independently proved log-degree bound. At even \(d\), the fixed-letter terms are even-weight single-valued and may equivalently be discarded in the ordinary primitive quotient. At odd \(d\), they need not be ordinary-decomposable, so the quotient by the fixed-letter span is essential.

Given any homogeneous diagonal polynomial \(Q\) of degree \(e\ge0\), set \(d=e+2\) and let \(P(X,Y)=\int_0^X\int_0^Y Q(u,v)\,dv\,du\), so \(P\) vanishes on both axes. Then the top map produces a nonzero rational multiple of \(B(N+1,Q)\) in that stated quotient whenever the diagonal class is nonzero there. This realizes all previously established diagonal complements on the one-edge graph family without a Gram numerator. For the \(B(4,X^8Y)\) complement to the ordinary W17 simple-pole span, take \(N=3\), \(P=X^9Y^2/18\). The active scalar is a single dimension-four unit-arm \(K_{3,3}\) plus its fixed unit edge, decorated by this \(P\). The graph normalization is \(-1/2\); its W17 quotient coefficient is therefore \(-B(4,X^8Y)/22\). This does not turn the decorated graph into an undeformed graph.


## Pure contrast-log witnesses

For \(P=(X-Y)^d\), the reducing term \(J_N[P_X+P_Y]\) vanishes identically. The full contrast-log scalar therefore has pure weight \(2N+d\). In even degree \(d\), modulo lower-weight products its only contribution is
\[
-\frac{4(d-1)}{N+1}B(N+1,(X-Y)^{d-2}),
\]
times the graph normalization, because \(P_{XY}=-d(d-1)(X-Y)^{d-2}\). At \(q=2,d=2\) this gives the primitive component \(+B(4,1)/2\) in a single nonnegative contrast-decorated graph. At \(q=4,d=4\), averaging \((X-Y)^2\) over the same diagonal symmetries gives \(2I_2/3\), so the normalized pure weight-eighteen graph sum has primitive \(+B(8,I_2)/720\). Neither statement transfers the primitive to the undeformed one-edge scalar.

The exact q2 mixed-log arithmetic, rational enclosure and independent position quadrature were each cold-replayed.

## Exact collapse of the full contrast power

For \(d\ge2\) the contrast formula is stronger than its primitive projection: the entire period is diagonal,
\[
 J_N[(X-Y)^d]=-\frac{4(d-1)}{N+1}B(N+1,X^{d-2}).
\]
Indeed \(z=w/(w-1)\) converts the logarithmic contrast to \(X(w)\), sends \(s\) to \(-s/B_0\), and sends \(F\) to \(-F\); the Jacobian contributes \(B_0^{-2}\). Since \(N\) is odd, this gives the integral of \(F^N X^d/(sB_0)\). In its radial integration, the divergence of the radial vector times \(s^{-2}\) is zero. Applying it to \(F^{N+1}X^{d-1}/s^2\) instead gives
\[
 0=-(N+1)\int F^N X^d/(sB_0)
      +2(d-1)\int F^{N+1}X^{d-2}/s^2.
\]
The same puncture estimates control the boundary terms; the quotient is smooth across the remaining real line. Thus the claimed coefficient uses the complete diagonal, with no fixed-letter remainder. In particular \(q=2,d=2\) gives \(B(4,1)/2\) for the *whole* decorated period, \(q=2,d=4\) gives \(B(4,I_2)\), and \(q=4,d=4\) gives \(B(8,I_2)/720\) for the whole positive weighted contrast-decorated sum. For these comparisons reflection and inversion give \(B(m,X^2)=2B(m,I_2)/3\).

### Cold exact quadratic and quartic controls

For the unit \(q=2\) graph the complete quadratic and quartic contrast scalars are, respectively,
\[
\frac{200448}{875}\zeta(2)^4-1296\zeta(3)\zeta(5)-\frac{3456}{5}\zeta(5,3),
\]
\[
\frac{21924864}{2695}\zeta(2)^5-82296\zeta(3)\zeta(7)+\frac{13392}{7}\zeta(5)^2-\frac{81216}{7}\zeta(7,3).
\]
The [quadratic exact](period_q2_fixed_edge_quadratic_contrast_EDS.py) and [quartic exact](period_q2_fixed_edge_quartic_contrast_EDS.py) replays were cold-executed. Separate [quadratic position](period_q2_fixed_edge_quadratic_contrast_position.py) and [quartic position](period_q2_fixed_edge_quartic_contrast_position.py) quadratures gave approximately \(35.75304089828\) and \(185.14271065002\). These are independent numerical checks of the full scalar, not part of the exact zeta reduction.
