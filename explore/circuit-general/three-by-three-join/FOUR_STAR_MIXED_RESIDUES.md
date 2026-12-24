# Four independent stars: reduction of the mixed logarithmic diagonal to the known K3,4 period

**Scope and result.** Let \(G\) contain all edges between three hub vertices and four independent leaf vertices. Add any subset of the three hub-to-hub edges, but no leaf-to-leaf edges. At integer \(q\) take the positive scalar cotree form with positive integer \(\alpha_e\), total \(\sum_e\alpha_e=q(|E|-6)\), and the strict proper-subgraph inequalities. Its value belongs to the rational span of
\[
 1,\quad\zeta(3),\quad\zeta(5),\quad\zeta(3)^2,\quad\zeta(7),
 \quad P_{6,4},\quad
 W_9=\zeta(9)-\frac{144}{187}\zeta(3)^3.
\]
This is an all-integer-level upper bound for **four** independent stars. With no or one hub edge the weight-nine direction is absent. Equality thresholds below are claims about spans, not numerical independence. No extrapolation to five stars is made. The only imported scalar not present in the lower-degree ordinary simple-pole rows is the known bare \(K_{3,4}\) period \(P_{6,4}\). A new exact example below has both \(P_{6,4}\) and \(W_9\) nonzero formally.

## Normalizations and where the new residue appears

Put \(b_e=q-\alpha_e\) on present edges and zero on absent hub edges. Original weights sum to \(6q\); all present \(b_e\) lie in \((0,q)\) and each leaf's three powers has sum \(>q\) by deleting that leaf in the original strict face test. Fix hubs 0,1 at unit distance; at every otherwise free vertex use \(d^{2q}x/\pi^q\). Conversion of \(J_G\) to the positive Schwinger scalar \(I_q\) introduces \(\prod_e\Gamma(b_e)/\Gamma(q)\), with no factors for absent edges. The independent leaf integrations are positive, convergent one-loop triangles. Their fourfold product, multiplied by \(A^{-b_{02}}B^{-b_{12}}\), is integrated over the moving hub with plane measure
\[
 (-1)^{q-1}\frac{\Gamma(q)}{(2q-2)!}s^{2q-2}\frac{d^2z}{\pi}.
\]
Here \(b=\bar z,\ s=z-b,\ A=zb,\ B=(z-1)(b-1),\ X=\log A,\ Y=\log B,\ F=4iD(z)\). Use the same symmetric common excisions as the three-star calculation (disks of radius \(\epsilon\) about 0 and 1, large radius \(1/\epsilon\), horizontal strip of width \(2\delta\)), taking ordered finite parts first \(\delta\), then \(\epsilon\).

As for three stars, the coefficient linear in the formal shift \(F\mapsto F+\eta\) is regular at the generic diagonal: each term contains three regular unshifted triangles and one coefficient of \(F\) whose denominator order there is at most \(2q-3\); the measure contributes \(s^{2q-2}\). The extra hub line factors are regular along the generic diagonal. The same residue calculation as before then kills all linear-\(F\) simple diagonal terms after ordinary high-pole lowering. Even \(F\)-powers vanish as diagonal residues by reflection. The only remaining simple diagonal terms are
\[
 R(b)F^3 L/s,\qquad L\in\{1,X,Y\},
\]
with rational \(R\) having poles only at 0,1. For \(L=1\), use the completed cubic-diagonal identities of the three-star extension.

For a rational primitive \(J\) satisfying \(J'=R\), the tangential derivative \(\mathcal T=\partial_z+\partial_b\) gives the boundary term \(\mathcal T(JF^3L/s)\), an ordinary term \(-3JF^2L(\mathcal TF)/s\), and \(-JF^3\mathcal TL/s\). The first is a rational boundary finite part in the existing prescription; the second is ordinary because \((\mathcal TF)/s=-X/[(z-1)(b-1)]+Y/(zb)\). In the last term split \(\mathcal T L=1/(z-i)+1/(b-i)=2/(b-i)-s/((z-i)(b-i))\) for \(i=0\) or \(1\). Its remaining diagonal is a **log-free** cubic with rational coefficient and is already handled. This covers polynomial \(R\) and poles of order greater than one.

For simple poles, reflection replaces \(1/(b-i)\) by \((\mathcal T X)/2\) or \((\mathcal T Y)/2\) against \(F^3L/s\). The same-letter and mixed symmetric terms are tangential derivatives of \(X^2/4,Y^2/4,XY/4\). Their boundary parts are rational and their ordinary redescents have \(F^2\) and at most three logs. The antisymmetric mixed residue is
\[
 M=\frac{F^3}{s}(Y\mathcal TX-X\mathcal TY)
   =-\frac14(\partial_z-\partial_b)\frac{F^4}{s}
     -\frac12\frac{F^4}{s^2}.
\]
This exact pointwise identity uses \((\partial_z-\partial_b)s=2\),
\(\partial_zF=X/(z-1)-Y/z\), and \(\partial_bF=-X/(b-1)+Y/b\).
The coefficient of \(M\) is \(+1/4\) for \(R=1/b,L=Y\), and \(-1/4\) for \(R=1/(b-1),L=X\); each also has its symmetric \(XY/4\) primitive term.

## Regularization-compatible boundary vanishing

The identity holds before integration on each common cut domain. The total derivative of \(F^4/s\) has **zero** cutoff boundary limit, not just a convention-dependent finite part. On real intervals away from 0 and 1, \(F=0\) on the axis and is smooth, so \(F^4/s=O(|\operatorname{Im}z|^3)\). Near each finite puncture the displayed first derivatives imply
\[
 |F(z)|\le C\,|\operatorname{Im}z|\,(1+|\log |z-i||).
\]
For example near 0, integrate the derivative in the vertical direction from the real axis. The absolute integrand is bounded by \(C(1+|\log \sqrt{x^2+t^2}|)\), and \(\sqrt{x^2+t^2}\ge(t/|y|)\sqrt{x^2+y^2}\) makes that integral at most \(|y|(C+C|\log|z||)\). Translation/relabeling gives the bound at 1. Thus each small-circle integral of the primitive is \(O(\epsilon^4(1+|\log\epsilon|)^4)\). At infinity the inversion symmetry of Bloch–Wigner gives \(F^4/s=O(|z|^{-5}(1+\log |z|)^4)\), so the large-circle boundary vanishes too. First remove the strip at fixed excluded disks and fixed large circle, then remove the circular cuts; the ordered prescription agrees with this zero boundary. The other derivatives above only use the preexisting finite-part boundary formula: the identities are at finite cutoffs, and the finite parts remain rational by the same local expansions of \(F,X,Y\) at 0,1 and infinity.

Thus the antisymmetric integral is precisely \(-\tfrac12\int F^4/s^2\,d^2z/\pi\). This is absolutely convergent and is the ordinary bare \(K_{3,4}\) at \(q=2,\alpha_e=1\): each \(H_2=F/s\), the angular factor is \(-s^2/2\), and all the gamma factors are one. The original normalization is independently confirmed by [Schnetz, arXiv:hep-th/9912149](https://arxiv.org/pdf/hep-th/9912149), Eq. (27): \(B_0(1,1,1,1)=-27\zeta(5,3)/20+261\zeta(8)/80-81\zeta(3)\zeta(5)/32\), with the **descending** summation convention on p. 2. That paper's Eq. (1) uses \(d^4x/(4\pi^2)\); multiplying by \(4^5\) for the five free integrations gives our
\[
 P_{6,4}=-\frac{6912}{5}\zeta(5,3)+\frac{16704}{5}\zeta(8)-2592\zeta(3)\zeta(5).
\]
The positive direct Bloch–Wigner quadrature of our plane formula gives \(71.50608179656203\) at the middle refinement, versus \(71.50608179656193\) from the converted primary equation. This is verification of normalization, not a new evaluation of the original bare graph.

## Ordinary residues and the only new weight-nine direction

The remaining words are ordinary rational poles times \(F^nX^pY^r\). Their maximal \(p+r\) as a function of \(n=0,1,2,3,4\) is respectively \(5,4,3,1,0\), and all descendants under ordinary differentiation stay in these ranges. In particular the largest integrand weight \(2n+p+r\) is 8. Separate partial fractions and the pinned exact single-valued primitives give a finite ordinary simple-pole table. The only potential extra product from the degree-five rows is \(\zeta(3)\zeta(5)\). It cancels identically in the reduction: the only degree-five ordinary words with integrand weight seven are the paired terms \(+3JF^2X/((z-1)(b-1))\) and \(-3JF^2Y/(zb)\), where the simple-pole tangential primitive \(J\) is \(X^2/4,XY/4\) or \(Y^2/4\). Each of two corresponding exact table entries (ordinary locations 11 and 00) is \(-384\zeta(3)\zeta(5)\), for all three choices of \(J\). Thus their contributions cancel pairwise, not by a conjectured zeta relation. No other operation can raise total word degree from four to five. The sole weight-nine row is the quartic, \(F^4\), with values \(768\zeta(3)^3-\tfrac{2992}{3}\zeta(9)\) at \(00\) and \(11\), and half of these at \(01\) and \(10\). These give \(W_9\) as stated. With no or one added hub edge, fix a pair of hubs covering any extra edge. The quartic coefficient then has a polynomial numerator and only a diagonal denominator. Partial fraction along the diagonal and reflection produce only polynomial ordinary quartic factors, so by subsequent integration by parts the quartic simple poles have zero coefficient. Hence \(W_9\) is absent to every level in these two topologies. The replay uses WMAX=9 and independently checks each extra table cell by split and unsplit rational single-valued expansion. This table statement is finite and all coefficient operations on it are exact.

## Exact high-weight example

For two added hub edges \(01,02\), in lexicographic order on the present edges, at \(q=3\) take the convergent input \((2,2,1,1,1,1,2,2,2,2,2,2,2,2)\). The repaired plane reduction gives
\[
 2\zeta(3)-13\zeta(5)+23\zeta(3)^2-\frac{91}{4}\zeta(7)
 -\frac{13}{72}P_{6,4}-\frac{374}{9}W_9 .
\]
All six choices/orientations of the fixed hub pair agree exactly. This exact nonzero \(W_9\) coefficient and the separately identified \(P_{6,4}\) coefficient describe a larger formal arithmetic span than the previous three-star bound. No inference about numerical rational relations or irrationality is made.

## Sharp spans and independent positive check

With zero or one hub edge, the first six formal channels are jointly attained at q=3, and hence the six-generator real span is attained for every q≥3. With two hub edges the q=3 table has formal rank six; with two or three hub edges all seven formal channels are jointly attained at q=4 and the full span persists at every q≥4. In the displayed channel order the exact determinants of the two and three edge systems at q=4 are −34320747278609/533311672320000000 and −6364917691/135831217766400000000. To propagate the lower results, insert the cotree polynomial over itself: every summand is a positive higher-level integrand bounded by the original one and each basis value is the sum of those terms. Rank is a statement about explicit coefficient matrices, not about linear independence of the corresponding real constants.

The [ordinary table replay](period_four_stars_ordinary9_reference_thin.py) independently compares 124 split and unsplit residue evaluations against the pinned source checkout. The [exact graph replay](period_four_stars_mixed_residue_replay.py) produces the rank witnesses and the six anchor orientations. The [positive bare quadrature](period_four_stars_bare_p64_numerical.py) verifies the historical normalization.

For the displayed q=3 high-weight example, the four leaves all have triangular powers (2,1,1). The [independent positive nested quadrature](period_four_stars_high_direct.py) uses the same elementary normalized triangle integrand as [the three-star positive check](EXTRA_HUB_EDGES_ZETA7.md), with the fourth rather than the third power. The last refinement is 0.2487434986445388, versus 0.2487434986444601 from the exact expression. This is an independent numerical control, not part of the exact arithmetic proof.
