# Exact signed-line tetrahedra by a tensor chain

The [older all-integer span theorem](../three-stars/periods.md) already covers these scalar periods by a common finite-part triangle reduction. The census below measures coverage of this independent termwise-convergent tensor-chain route, not first evaluation or first knowledge of the period span.

The positive/zero-edge screen in [the previous packet](ZERO_EDGE.md) is not the last possible exact route. In the angular-moment reduction, a negative integer position power \(-m\) is the numerator \(|x-y|^{2m}\); it is **not** interpreted as a negative propagator variance or an undefined gamma factor. This packet evaluates the previously identified \(q=6\) example through this extra route.

## An explicit two-point tensor reduction

Let \(x\) be a vertex whose only negative-power incident line is \(xy\), with index \(-m\). Its other two legs link to vertices \(u,v\) with powers \(a,b\). Work with the anchors \(y=0\), \(u=e\) a unit vector, and integrate \(x\) before \(v\). Require \(0<a,b<q\) and \(a+b>q+m\). Introduce two positive Schwinger parameters, \(\rho>0\) their sum and \(r\in(0,1)\) the fraction of the first. The Gaussian mean in \(x\) is \(r u+(1-r)v\), and the covariance is \(1/(2\rho)\) in each coordinate. The exact moment is
\[
 \mathbb E\big[|x-y|^{2m}\big]=\sum_{j=0}^{m}\binom mj(q+m-j)_j\,
 \rho^{-j}|r u+(1-r)v-y|^{2(m-j)}.
\]
This follows by expanding the Gaussian generating function \((1-z/\rho)^{-q}\exp(z|\mu-y|^2/(1-z/\rho))\). If \(U=|u-y|^2,\ V=|v-y|^2,\ W=|u-v|^2\), then the remaining power is a multinomial power of \(r U+(1-r)V-r(1-r)W\). For \(\ell_1+\ell_2+\ell_3=m-j\), set \(c=a+b-q-j>0\) and
\[
 p_1=q-b+j+\ell_1+\ell_3,\qquad p_2=q-a+j+\ell_2+\ell_3 .
\]
Integrating the scale and fraction gives the coefficient
\[
 (-1)^{\ell_3}\binom mj(q+m-j)_j\,\frac{(m-j)!}{\ell_1!\ell_2!\ell_3!}
 \frac{\Gamma(c)}{\Gamma(a)\Gamma(b)}\mathrm B(p_1,p_2)
\]
of \(U^{\ell_1}V^{\ell_2}W^{-c+\ell_3}\). In particular no line with index \(-m\) was Schwinger-parametrized; the coefficient resulted from a polynomial numerator in a positive convolution. Each separate term converges because \(c,p_1,p_2>0\).

The remaining integration over \(v\) is the scalar two-point chain with powers \(b_{yv}-\ell_2,\ b_{uv}+c-\ell_3\), since \(U=1\). The factor for powers \(A,B\) in the range \(0<A,B<q,\ A+B>q\) is
\[
 \frac{\Gamma(q-A)\Gamma(q-B)\Gamma(A+B-q)}
 {\Gamma(A)\Gamma(B)\Gamma(2q-A-B)}.
\]
We require these inequalities on every outer term before claiming the route. The signed term is then an exact rational number at integral powers. The calculation can choose either endpoint of the numerator edge to integrate first, and either of the other two vertices as the nonzero anchor. Switching positions of the fixed unit-distance pair does not change the normalized position integral: the radial-scale delta argument applies to *any* pair, independent of the signs of the exponents, under the absolute convergence obtained from these beta bounds.

## Six-pole witness outside the previous screen

Use the edge order of the previous packets on \(K_{3,3}+e\). The \(q=6\) convergent tuple \((1,5,1,1,1,3,5,3,5,5)\) has deficits \((2,2)\). All choices of inversion vertex fail the zero-edge-only screen. Exchange right vertices 4 and 5 before applying the polynomial-moment reduction; the resulting tuple is \((1,5,1,1,3,1,3,5,5,5)\). For this anchor every one of the 690 nonzero tetrahedron pairs passes the route above or the preceding positive/zero route. Ninety pairs contain a negative line. The final scalar period is
\[
 -\frac{109}{210210}\zeta(3)^2
 +\frac{2400641}{1362160800}\zeta(3)
 -\frac{8813712709}{9415255449600}.
\]
The rational coefficients agree between an ordinary SymPy partial-fraction wheel evaluation and an exact coefficient-by-coefficient Fraction route expanding the multiplicity polynomial around each shifted pole. The companion replay uses the latter route to avoid repeatedly performing symbolic partial-fraction decompositions. It separately checks tensor-chain normalization by putting \(y=u\) and \(y=v\), where the numerator merely lowers one ordinary chain power by \(m\).

This removes one actual obstruction to the zero-only screen. It is not a classification of all six-loop topologies, nor an assertion that every other unscreened period reduces by an absolutely convergent negative-line convolution. The pole is 6 but the graph has five loops.



## Optional full six-pole scope census

Run `python3 verify_tensor_census.py` next to the other verifiers. The arm theorem covers 42,100 labelled inputs. The remaining 180 are classified into 18 automorphism orbits, and for each orbit the code screens the finite polynomial shifts with the beta conditions of the tensor-chain route. All pass; 90 inputs have sorted deficits (0,4), the other 90 have (2,2). The gate comprises exact bounded integer/rational tests, not numerical integration.
