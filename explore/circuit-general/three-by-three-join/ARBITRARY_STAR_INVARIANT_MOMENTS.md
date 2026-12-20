# Arbitrary independent star count: universal invariant Bloch–Wigner moments

Let \(G\) contain all edges between three hubs and \(N\) independent leaves, with any subset of additional edges among the three hubs and no edges among leaves. At integer \(q\) take convergent positive integer scalar indices \(\alpha_e\) of weight \(q(|E|-N-2)\). Use \(b_e=q-\alpha_e\) and fix two hubs at distance one. As in the three- and four-star proofs, every leaf is an independently convergent one-loop triangle (original vertex-complement inequality and individual powers in \((0,q)\)). The normalized integrand is the product of \(N\) triangle functions times \(A^{-b_{02}}B^{-b_{12}}\), multiplied by \(s^{2q-2}(-1)^{q-1}\Gamma(q)/(2q-2)!\). To recover \(I_q\), use the original \(\prod_e\Gamma(b_e)/\Gamma(q)\) prefactor; zero missing hub edges are omitted. The method below is a finite exact reduction, not an assertion that its unknown universal moments are MZVs or independent.

**Theorem.** Every such scalar period reduces to rational cutoff-boundary values, ordinary simple-pole residues with letters \(0,1,\infty\) of integrand weight at most \(2N\) (primitive weight at most \(2N+1\)), and finitely many universal absolutely convergent integrals
\[
 \mathcal B_{a,i,j}
 =-\frac12\int_{\mathbb C}\frac{d^2z}{\pi}
   \frac{F(z)^{2a+2}}{s^2}\,
   (X^2-XY+Y^2)^i\,[(X+Y)(2X-Y)(X-2Y)]^j,
\quad
 a\ge1,\quad i,j\ge0,\quad 2i+3j\le N-2a-2 .
\]
The sign in this definition is a convention; after replacing \(F=4iD(z)\) and \(s=2i\operatorname{Im}z\), the \(F^{2a+2}/s^2\) factor has constant sign away from its zero locus. The first moment \(\mathcal B_{1,0,0}\) is the known \(P_{6,4}\) of bare \(K_{3,4}\). At \(N=4,5\) it is the only member of this list. At \(N=6\) the additional possible moments are \(\mathcal B_{2,0,0}\) and \(\mathcal B_{1,1,0}\); no exact values claimed here.

## Local reduction of arbitrary diagonal residues

Each triangle has degree at most one in \(1,X,Y,F\); the product has degree at most \(N\), assigning weights \(1,1,2\) to \(X,Y,F\). Ordinary rational/diagonal partial fraction and lowering poles \(s^{-r}\) for \(r>1\) preserve these bounds: differentiating \(F\) lowers weight and replaces it by one log, and differentiating a log lowers degree. Every leftover diagonal has \(R(b)s^{-1}\), with poles of \(R\) only at 0 and 1. The linear shifted-\(F\) residue argument for three/four stars works verbatim: the coefficient linear in \(F\mapsto F+h\) shifts only one triangle, of \(s\)-pole order at most \(2q-3\), while the other \(N-1\) triangles and hub exterior factors are regular in the formal local ring. Thus it kills all \(F\)-linear diagonal residues. Even \(F\)-powers remove the diagonal by reflection.

For odd \(F^{2a+1}\), \(a\ge1\), there are at most \(N-2a-1\) extra logs. Denote \(T=\partial_z+\partial_b\), \(R_\perp=\partial_z-\partial_b\). A polynomial term or higher pole in \(R(b)\) has a rational primitive \(J(b)\); integrate its tangential derivative in \(JF^{2a+1}X^pY^r/s\). The term with \(TF\) has no diagonal; the terms with \(TX\) and \(TY\) have one fewer log in their diagonal part because
\[
 T X=2/b-s/(zb),\qquad T Y=2/(b-1)-s/((z-1)(b-1)).
\]
Thus rational primitives terminate by the log degree, after partial fractions in \(b\).

A simple pole at 0 or 1 reflects to \(TX/2\) or \(TY/2\) in the integrated term. The exact quotient identities are
\[
 \tfrac12 X^pY^r T X
 =\tfrac{T(X^{p+1}Y^r)+rX^pY^{r-1}(YTX-XTY)}{2(p+r+1)},
\]
\[
 \tfrac12 X^pY^r T Y
 =\tfrac{T(X^pY^{r+1})-pX^{p-1}Y^r(YTX-XTY)}{2(p+r+1)}.
\]
The gradient terms yield rational cutoff boundaries and ordinary residues, since \(TF/s=-X/((z-1)(b-1))+Y/(zb)\). The remaining mixed term has a log polynomial \(Q(X,Y)\) of degree at most \(N-2a-2\). It obeys the pointwise identity
\[
 Q\,\frac{F^{2a+1}}{s}(YTX-XTY)
 =-\frac{R_\perp(QF^{2a+2}/s)}{2a+2}
   +\frac{R_\perp(Q)F^{2a+2}}{(2a+2)s}
   -\frac{2Q F^{2a+2}}{(2a+2)s^2}.
\]
The second term is ordinary since \(R_\perp(Q)/s=-Q_X/A-Q_Y/B\). The first cutoff boundary vanishes exactly: near 0 and 1 the primitive has a positive power of \(|\operatorname{Im}z|\) times a log polynomial (use the same Bloch–Wigner derivative bound as in the four-star proof), at infinity it decays by inversion, and on compact real intervals away from 0 and 1 it vanishes to positive order. The last term is absolutely convergent; its poles are dominated by the vanishing powers of \(F\), even with the remaining logarithms. All identities are applied before taking the same ordered strip/disk finite parts; ordinary cutoffs and other rational boundaries are those of the earlier proof.

## Möbius projection and weight bound

The measure \(F^{2a+2}d^2z/s^2\) is invariant under \(z\mapsto1-z\) and \(z\mapsto1/z\). Inversion sends \((X,Y)\mapsto(-X,Y-X)\), and reflection swaps \(X,Y\). These generate the six permutations of the triple \(((2X-Y)/3,(2Y-X)/3,-(X+Y)/3)\). Therefore the integral of \(Q\) equals that of its average under these permutations. By the elementary symmetric polynomial theorem for three variables whose sum is zero, this average is a polynomial in \(I_2=X^2-XY+Y^2\) and \(I_3=(X+Y)(2X-Y)(X-2Y)\) with weighted degree at most the original degree. This proves the stated moment list. In particular log-degree-one mixed terms integrate to zero at \(N\le5\); their ordinary correction does not vanish in general.

All ordinary terms have integrand transcendental weight at most \(2N\). In the tangential primitive step an extra log raises weight by one, while removing one \(F\) in favor of one \(\log\) lowers weight by one. In the mixed ordinary correction the \(F\) gained relative to the residual is balanced by the log lost to the quotient and the derivative, preserving the weight bound. Ordinary integration by parts lowers weight before the simple-pole endpoint calculation. This proves the claimed bound on weights of the ordinary residue subproblem, not a weight prediction for unknown universal moments. For \(N>5\) the two new kinds of moment are a genuine new task, rather than presumed absent.

## Boundary rationality at unbounded nonnegative word degree

The cutoff identity applies with all exponents \(i,j,k,l\in\mathbb Z\) and \(r,n,p,q\in\mathbb Z_{\ge0}\) in the primitive \(H=z^i(z-1)^j b^k(b-1)^l s^{-r}F^nX^pY^q\), with no degree bound. At each finite \((\epsilon,\delta)\), Stokes gives the sum of actual horizontal and circular boundary integrals. The top and bottom horizontal endpoints are equal and even in \(\delta\), while orientations are opposite. Their local difference is odd Laurent in \(\delta\) and has no constant term. On every circle the missing arc half-angle is \(\arcsin(\delta/\rho)\), odd in \(\delta\). An angular Laurent monomial except the simple pole gives either zero or an odd power of that half-angle when integrated on a small semicircle; at the simple pole the upper/lower semicircle residues cancel. Thus the strip constant is the average of contours immediately inside/outside the two angular poles, not an uncontrolled principal-value substitution.

At the zero circle, the radial logarithm is \(X=2\log\rho\), and the radial constant at zero logarithm sets it to zero. If \(p>0\) the zero-circle finite part vanishes; if not, use the finite Taylor coefficients of \(F=2(\operatorname{Li}_2(z)-\operatorname{Li}_2(b))\) and \(Y=\log(1-z)+\log(1-b)\). For given rational powers only bivariate total degree \(D=r-1-i-k\) is required. The zero-circle answer is a finite rational sum of the associated coefficients with the explicit binomial residue of \(t^{2a-1}(t^2-1)^{-r}dt\), averaged over the two circles. The one and infinity answers follow by exact circle transformations \(z\mapsto1-z\), \(z\mapsto1/z\), with \(F\) negated and their elementary logarithm substitutions. This uses no bounded weight hypothesis: raising any nonnegative numerator degree either increases the finite Taylor coefficient convolution or kills its contribution at fixed \(D\). Hence the cutoff derivative term is rational for all degrees. This is the argument of the pinned [boundary prescription](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/a2a2f09724735498075b8050a9ec0b02d33f87c7/explore/circuit-general/three-stars/boundary.md), made explicit about the arbitrary-degree use.

The standalone formal replay uses Python standard library only. It checks both polynomial quotient formulas over rational bivariate polynomials, verifies the exact permutations of the invariant triple and expressions of \(I_2,I_3\) in its elementary symmetric polynomials, and, when passed the pinned boundary.py path, compares 204 diverse boundary parameters including high dilogarithm degrees against direct exact bivariate Taylor convolution rather than the pinned differential recurrence. All three circles are compared under the stated orientation and cutoff order. The infinite-family claim follows from the finite-degree argument above, not from the parameter sweep.

Run `python3 period_arbitrary_n_star_formal_replay.py` in this directory for the polynomial and invariant checks, or pass the path to the pinned `explore/circuit-general/three-stars/boundary.py` to compare rational boundary coefficients. See the [four-star arithmetic case](FOUR_STAR_MIXED_RESIDUES.md) for a complete period-space evaluation when the single universal moment is known.

[Qualitative MZV membership](STAR_QUALITATIVE_MZV_MEMBERSHIP.md) follows by applying the existing single-valued primitive theorem. It does not evaluate the universal moments or fix a minimal period basis.
