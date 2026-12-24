# Exact all-level scalar periods with two or three extra edges among the hubs

Take the complete cross graph on hubs \(0,1,2\) and leaves \(3,4,5\), together with either the extra edges \(01,02\), or the three edges \(01,02,12\) among the hubs. No edge between leaves is allowed. Let \(E\) be its edge set and \(h=|E|-5\). At integer level \(q\), use the positive projective scalar normalization
\[
 I_q(G;\alpha)=\int_\Omega \frac{\prod_e t_e^{\alpha_e}}{U_G(t)^q},\qquad
 U_G=\sum_{\text{spanning trees }T}\prod_{e\notin T}t_e,\qquad
 \sum_e\alpha_e=qh,
\]
where \(\Omega\) is the positive logarithmic measure in a chart fixing one resistance. Assume positive integer \(\alpha_e\) and strict proper-subgraph convergence. Put \(b_e=q-\alpha_e\) on present edges and \(b_e=0\) on absent hub edges.

**Theorem.** These periods lie in \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)+\mathbb Q\zeta(3)^2+\mathbb Q\zeta(7)\) for every convergent integer level. The two-extra-edge graph attains this entire span for \(q\ge3\); the three-extra-edge graph attains it for \(q\ge4\). This refers to spans of real numbers: the exact formal coefficient of \(\zeta(7)\) can be nonzero, with no assertion that the five listed real numbers are linearly independent. This extends the repository's earlier one-extra-edge theorem by a new cubic-diagonal step; that theorem already settles the one-edge case with its smaller list of four generators. The previously proved nonnegative-left-defect slice on these larger graphs still has the smaller three-generator span, since that slice admits another factorization. The upper bound here does not require any condition on the left defects.

## Scalar normalization and the three-star factorization

For the normalized anchored position integral with two specified vertices at \(0\) and a unit vector, measures \(d^{2q}x/\pi^q\) at all four free vertices, and powers \(|x_i-x_j|^{-2b_{ij}}\), the conversion is \(I_q=(\prod_e\Gamma(b_e)/\Gamma(q))J\). The position-to-projective conversion follows by introducing conductances for each propagator, performing the four anchored Gaussian integrals, integrating the common scale to obtain \(\Gamma(q)\Phi^{-q}\), then inverting the conductances. The position weight sum is \(5q\). Thus anchor choices agree by unit-Jacobian change of origin and homogeneous radial slicing: the radial shell where any nonzero pair distance is between \(1\) and \(\exp(1)\) contributes \(\int d\rho/\rho=1\) on every direction. This is a statement for positive densities before proving separate termwise convergence. Missing edges are omitted, not normalized by \(\Gamma(0)\).

Fix hubs 0,1 and write \(z\) for the complex coordinate of hub 2 after rotation reduction; \(b=\bar z\) in the following plane formulas, \(s=z-b\), \(A=zb\), \(B=(z-1)(b-1)\), \(X=\log A\), \(Y=\log B\), and \(F=P_{01}-P_{10}=4iD(z)\) as in the pinned single-valued convention. The fixed \(01\) propagator is identically one. Each leaf is a separately convergent \(H_q(b_{0v},b_{1v},b_{2v})\) one-loop triangle: its individual powers lie in \((0,q)\) and their sum exceeds \(q\) by the strict vertex-complement test. Tonelli gives the real Euclidean integral of their product times \(A^{-b_{02}}B^{-b_{12}}\). The measure in its complex-plane representation is
\[
 \frac{(-1)^{q-1}\Gamma(q)}{(2q-2)!}s^{2q-2}\frac{d^2z}{\pi}.
\]
The extra hub multipliers only shift the ordinary \(A,B\) powers of the combined coefficient, so the earlier exact triangle recurrences and gamma prefactors are unchanged. All numerical and exact tests use this normalization and the lexicographic unordered-edge order.

## The cubic-diagonal step absent from the earlier upper bound

Use the earlier theorem's common disk and strip finite parts, and reduce all diagonal poles of order greater than one by the same weight-lowering integration by parts. Multiplying by \(A^{-b_{02}}B^{-b_{12}}\) preserves formal regularity along the generic real diagonal, and also preserves absence of a negative \(s\) power in the coefficient linear in the constant shift \(F\mapsto F+h\); those multipliers are regular in \(s\) with \(b\ne0,1\). Thus the same linear-residue test eliminates all remaining \(F\)-linear diagonal poles. Reflecting \(z\leftrightarrow b\) still eliminates even powers. Cubic poles now may have \(R(b)F^3/s\) with a rational \(R\) having poles at 0 and 1, not just a polynomial \(R\). Ordinary residues of cubic terms can now survive too.

Write \(\mathcal T=\partial_z+\partial_b\), which annihilates \(s\). For a polynomial term or a higher-order ordinary pole of \(R(b)\), take its rational primitive \(J(b)\) and use
\[
 \frac{R(b)F^3}{s}=\mathcal T\!\left(\frac{JF^3}{s}\right)
       -\frac{3JF^2}{s}\mathcal TF,\qquad
 \frac{\mathcal TF}{s}=-\frac{X}{(z-1)(b-1)}+\frac{Y}{zb}.
\]
For the simple pole \(1/b\) (respectively \(1/(b-1)\)), reflection in the symmetric common domain replaces \(R(b)\) by the average of its values at \(b\) and \(z\), since \(F^3/s\) is invariant. That average is \(\mathcal T(X/2)\) (respectively \(\mathcal T(Y/2)\)). The same identity with \(J=X/2\) or \(Y/2\) removes the diagonal pole. No ill-defined separate \(\log b\) primitive is used. Its tangential derivative is integrated by parts on the common cut domain before taking the finite parts. The previous rational boundary formula applies without modification to these degrees; at a derivative in \(b\), interchange \(z,b\) to use the existing \(z\)-boundary rule. The transposed primitive has the same sign because the cubic and the denominator both change sign.

The non-boundary output of these identities is ordinary (no diagonal pole); it has at most quadratic \(F\), and at most two logs in that case. Ordinary partial fractions and reduction to two simple poles lower transcendental weight whenever a derivative hits the word. Thus only the existing simple-pole table of weight at most six in the integrand, including \(F^3\), plus the twelve additional monomials with \(n+p+r=4\), \(2n+p+r\le6\), are needed. The 48 exact additional integrals were independently compared via the split Laurent contraction and the unsplit single-valued primitive tensor expansions, both using pinned rational MZV algebra through weight seven; they agree term by term. The list below orders the two-pole locations as \(00,01,10,11\), with a pole at 1 given by \((z-1)^{-1}\) or \((b-1)^{-1}\).

| \(n,p,r\) for \(F^n X^pY^r\) | \(00\) | \(01\) | \(10\) | \(11\) |
| --- | ---: | ---: | ---: | ---: |
| \(0,0,4\) | \(48\zeta(5)\) | 0 | 0 | 0 |
| \(0,1,3\) | \(12\zeta(5)\) | \(-12\zeta(5)\) | \(-12\zeta(5)\) | 0 |
| \(0,2,2\) | \(8\zeta(5)\) | \(-8\zeta(5)\) | \(-8\zeta(5)\) | \(8\zeta(5)\) |
| \(0,3,1\) | 0 | \(-12\zeta(5)\) | \(-12\zeta(5)\) | \(12\zeta(5)\) |
| \(0,4,0\) | 0 | 0 | 0 | \(48\zeta(5)\) |
| \(1,0,3\) and \(1,3,0\) | 0 | 0 | 0 | 0 |
| \(1,1,2\) and \(1,2,1\) | 0 | \(-24\zeta(3)^2\) | \(24\zeta(3)^2\) | 0 |
| \(2,0,2\) | \(-126\zeta(7)\) | \(-112\zeta(7)\) | \(-112\zeta(7)\) | \(-224\zeta(7)\) |
| \(2,1,1\) | \(-112\zeta(7)\) | \(-105\zeta(7)\) | \(-105\zeta(7)\) | \(-112\zeta(7)\) |
| \(2,2,0\) | \(-224\zeta(7)\) | \(-112\zeta(7)\) | \(-112\zeta(7)\) | \(-126\zeta(7)\) |
| \(3,0,0\) (already tabulated, now retained) | 0 | \(63\zeta(7)\) | \(-63\zeta(7)\) | 0 |

All boundary terms are rational. The two corrections introduce no poles other than the ordinary \(0,1,\infty\) poles, so no new diagonal cycle is needed. This yields the asserted five-generator upper bound at **every convergent integer level**, not merely in the first observed tables.

## Exact lower-span checks and the positive Euclidean control

The exact scalar replay recomputes all 20 \(q=3\) orbits for two extra edges and all three \(q=3\) orbits for three extra edges, testing all six fixed-anchor orientations at each orbit. Using formal coefficient order \((1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7))\), five \(q=3\) rows on the two-edge graph give determinant \(245/144\). Five \(q=4\) rows on the full hub triangle give determinant \(-557/622080000\). The full triangle has only three orbits at \(q=3\); their formal coefficient rank is three. All rows in the lower-span checks pass the positive integer convergence screen. Multiplication by \(U_G/U_G\) expresses each level's period as a finite sum at the next level by positive cotree expansion. Each summand is bounded by the original integrand, so the attained spans propagate to all greater levels.

In the six-loop example with two extra edges, take \(\alpha=(1,2,1,1,1,2,2,2,2,2,2)\) in lexicographic edge order. Its original endpoint-defect triple is \((3,-1,-2)\), outside the nonnegative-defect slice; all proper convergence inequalities hold. The exact value is
\[
 -\frac14-23\zeta(3)+35\zeta(5)-9\zeta(3)^2+\frac{21}{4}\zeta(7).
\]
In the order of the five two-extra-edge witnesses printed by the replay, call the values \(A_1,\ldots,A_5\). Solving their exact coefficient matrix gives the positive-graph period identity \(\zeta(7)=4A_1/21-12A_2/7+8A_3/7+44A_4/7-4A_5\). It isolates a known constant but supplies no new arithmetic classification.

There is an independent direct positive Schwinger-parameter check for this row that uses neither the triangle recurrence nor cubic Stokes identities. The three leaves have identical powers \((2,1,1)\). In the triangle simplex use coordinates \(\lambda_0=u,\lambda_1=(1-u)t,\lambda_2=(1-u)(1-t)\). Then \(H_3(2,1,1)=\int_0^1dt\int_0^1du\,u/[c+(a-c)u]\), \(a=t+A(1-t)\), \(c=Bt(1-t)\); the \(u\) integral is \((a-c-c\log(a/c))/(a-c)^2\) with the continuous limit \(1/(2c)\). Anchoring \(0,1\) and setting \(z=\exp(\ell+i\theta)\), positivity and reflection give the original period as
\[
 \frac4{3\pi}\int_{-\infty}^{\infty}d\ell\int_0^\pi d\theta\,
   e^{4\ell}\sin^4\theta\,H_3(2,1,1)^3 .
\]
Nested real Gaussian quadrature gives 0.68452919096 on the last reported refinement, versus 0.68452917770 from the exact expression. Earlier refinements approach from above as the reference is approached. This numerical check is independent of the delicate subtraction but not used to identify coefficients or infer any irrationality.

## Replays

- `period_extra_hub_edges_zeta7_replay.py`: exact orbit and rank checks.
- `period_extra_hub_edges_ordinary4_reference_thin.py`: split and unsplit ordinary residue comparison against the pinned checkout.
- `period_extra_hub_edges_zeta7_direct_quadrature.py`: independent positive numerical quadrature.
