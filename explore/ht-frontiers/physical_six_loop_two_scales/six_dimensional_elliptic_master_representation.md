# Two split coordinates per branch: exact elliptic masters for the complete six-loop period

This advances the exact 8-dimensional split-coordinate reduction to an **exact 6-dimensional outer representation**, allowing one-dimensional genus-one or length-two elliptic masters inside the integrand. The original 12-dimensional signed coefficient, b=34 insertion, and two complete scale integrations are unchanged. This neither proves that any top elliptic master survives the actual signed sum nor evaluates the full graph's sign or arithmetic.

## A fixed split monomial

In one normalized terminal triangle write the three totals as \(A,B,c+d>0\). Fix the third split to \(a_3=c>0,b_3=d>0\), and vary \(a_1=x\in[0,A]\), \(a_2=y\in[0,B]\); therefore \(b_1=A-x,b_2=B-y\). The normalized \(z\)-only Jacobian between these raw split coordinates and the previous fractions is constant in \(x,y\). Let \(\alpha,\beta\in\frac12+\mathbb Z\) be the two star determinant exponents of one signed numerator monomial after the prior scale steps. Its two-variable integral, up to terms depending only on fixed coordinates, is
\[
 \int_0^B\!\!\int_0^A x^p(A-x)^q y^r(B-y)^s\, a(x,y)^\alpha b(x,y)^\beta\,dx\,dy,
\]
where \(a=\Delta(a_{\rm star})=(y+c)x+cy\), \(b=\Delta(b_{\rm star})=(B-y+d)(A-x)+d(B-y)\), and \(p,q,r,s\) are nonnegative integers. For every actual polynomial monomial, \(\alpha=25/2-(p+r+m)\) and \(\beta=25/2-(q+s+n)\), where \(m,n\) are the exponents from the held split coordinate after opposite-edge relabeling. Each original time degree is at most 14: an uncorrected factor is multiaffine, a radial correction is the product of two such factors, and j corrections among nine factors followed by \(K^{5-j}\) give \(9+j+5-j=14\). Thus
\[
 \alpha+p+r\ge-3/2,\qquad \beta+q+s\ge-3/2.
\]
These ensure absolute integrability at both possibly exceptional corners \((x,y)=(0,0),(A,B)\): locally \(a\) or \(b\) is bounded above and below by positive constants times distance in the sum coordinates, and the radial power including the 2D Jacobian is strictly greater than −1. No individual fixed-outer split monomial needs endpoint subtraction.

## Rational first primitive; only one possible logarithm

Define \(u=y+c\), \(v=B-y+d\), \(a_0=cy\), \(b_0=vA+d(B-y)\), \(K=u b_0+v a_0>0\). Set \(T^2=va/(ub)\), taking the positive square root on the physical interval. Then
\[
 a={K\over v}{T^2\over1+T^2},\quad b={K\over u}{1\over1+T^2},\quad
 x=\frac{(K/v)T^2/(1+T^2)-a_0}{u},\quad
 dx={2K\over uv}{T\,dT\over(1+T^2)^2}.
\]
Consequently the x integrand is a rational even function of \(T\) times \(dT\), with \(y\)-dependent common algebraic factor rational in \(y\) times \(1/\sqrt{uv}\). The only possible finite poles are \(0,\pm i\), and the Laurent powers at 0 and ∞ have even parity, so there are no residues there. The primitive is rational plus a rational coefficient times \(\arctan T\) (equivalently one logarithm of \((1+iT)/(1-iT)\)). All rational coefficients can be found by finite partial fractions over \(\mathbb Q(i)\) in \(T\). This assertion permits the log coefficient to vanish.

Indeed the only potential log coefficient is determined by the Laurent residue at \(x=\infty\): this point lifts to \(T=\pm i\). Up to the nonzero phase chosen at infinity the residue is the coefficient of \(z^{D+1}\) in
\[
 (1-Az)^q(1+(a_0/u)z)^\alpha(1-(b_0/v)z)^\beta,\qquad D=p+q+\alpha+\beta.
\]
If \(D<-1\) it vanishes. For the actual sum, after consistently using the physical square root at positive x, all residues can be added before concluding whether the arctangent is present. There is no conclusion about nonzero combined residue here.

At \(y=0\), the endpoint \(x=0\) has \(T_0=O(\sqrt y)\). Expanding \(x^p\) in the rational parametrization at that endpoint uses terms \(a_0^{p-j}T^{2j}\) times functions regular in \(T^2,y\). A nonconstant primitive term therefore has extremal local behavior \(y^{p-j}T_0^{2\alpha+2+2j}=O(y^{\alpha+p+1})\) (when this exponent is nonnegative, analytic bounded terms can also occur). Multiplication by \(y^r\) yields exponent \(>-1\). The explicit rational coefficients are regular in \(y\) at this endpoint because \(u,v,K\) are nonzero there. The endpoint \(x=A,y=B\) is the same with \(T\mapsto1/T\), \(a\leftrightarrow b\). The remaining two endpoint combinations are regular. Thus a primitive normalized using the displayed rational/atan decomposition gives two separately integrable endpoint contributions, not merely a delicate difference of divergent endpoint integrals. The potential constant \(\pi/2\) from \(\arctan T\) at \(T=\infty\) has regular coefficient and causes no divergence.

## Genus-one endpoint covers, and why they need not be combined

For \(e=0,A\), put \(a_e=a(e,y), b_e=b(e,y)\). A common cover for the primitive prefactor and its endpoint is the normalization of
\[
 Z^2=uv,\qquad H^2=a_e b_e.
\]
Indeed \(T_e=va_e/(ZH)\). For \(e=0\) the branch roots of the first square are \(-c,B+d\), and those of the second are \(0,B+Ad/(A+d)\). For \(e=A\), the second roots are \(-Ac/(A+c),B\). Each list of four is strictly distinct for all positive input parameters. Neither quadratic has a branch point at infinity. Thus the independent degree-four biquadratic cover has four branch points of index two, each with two preimages. Riemann–Hurwitz gives \(2g-2=-8+8=0\), genus one, for each endpoint separately. In particular a generically joint rationalization of \(Z,T_e\) on one rational parametrizing curve is impossible (a nonconstant map from \(\mathbb P^1\) to this genus-one curve contradicts Riemann–Hurwitz).

The second y integration consists on each such curve of a meromorphic differential term plus a meromorphic differential multiplying a logarithm of a meromorphic function on that same curve. It is therefore a definite elliptic integral, or at most a length-two iterated elliptic integral in the latter term, plus ordinary logarithm boundary normalizations. Use the real branch \(0<y<B\); the preceding estimates justify the endpoint limit. This does not require working on the compositum of the two different endpoint covers: subtract their two integrals with consistent rational/atan primitive. It also does not assert that the combination needs genus one as a function, still less that a fixed value is nonordinary in arithmetic.

Apply these fixed-outside masters independently in both physical branches after the s-polynomial coefficients are collected. There is a finite separation by time monomials with both possible singular corners controlled as above. The remaining space consists of four terminal triangle ratios and one remaining split coordinate in each branch, dimension 6. Keep the complete signed sum intact at its outer boundaries; no termwise all-dimensional convergence claim is imposed.

## Complementary full split-exchange symmetry

Exchanging the two leaf stars in one branch permutes two ordered three-edge blocks, giving exterior sign \((-1)^9=-1\). All scalar factors and the shape measure are unchanged under replacing all \(\theta_i\) by \(1-\theta_i\), provided the two interior leaf sources are exchanged as well. Thus the integrated branch kernel is antisymmetric in the two leaf sources at fixed common port data. In the full graph the source polynomial of degree six, which exists by absolute convergence and bounded physical currents, has each leaf-source difference as an exact factor by the same graph automorphism. This gives forced zero for equal leaf sources, but no zero or positivity theorem for the actual unequal pair. The quadratic-chart endpoint covers above remain distinct even though full complement exchange can relate them at simultaneously exchanged outer parameters.
